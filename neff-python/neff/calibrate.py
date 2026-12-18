"""calibrate subcommand: three tiers per (disease, cell type), or not graded, set by the design and, for adequate contrasts, by between-source agreement (the paper's Box 1, Steps 2 and 3).

  adequate           direct-edge n_eff ≥ 40 (direct edge = one source with ≥1 donor on each side): estimate within source, with the source as a covariate.
                     If the stratum has ≥2 sources with ≥5 donors on each side, between-source consistency ρ is computed (the additivity statistic of
                     the paper's Methods); ρ ≤ 0.5 moves the contrast to limited. If no pair of sources has both ceilings > 0.2,
                     "consistency not testable" is recorded, and the contrast stays adequate only if one source reaches n_eff 40 by itself.
  limited            direct edges but direct n_eff < 40: the same analysis, read as limited.
  confounded         no direct edge (connected only through other diseases, or disconnected): reports where π₁ lies in the sham-contrast null and a
                     calibrated z for every gene; never reports naive calls. Nothing is reported when fewer than 3 qualifying healthy sources
                     (≥5 donors) lie outside the disease's sources, or there are fewer than 5 affected donors (report = nothing).
  not graded         no tier: the only recorded batch column is the clinical grouping itself, declared with --batch-is-clinical. When the source column
                     refines the disease label (each level holds a single disease label) only a warning is given: a purely nested laboratory design
                     looks the same, and the table cannot tell them apart.
  Guard: a donor appearing in ≥2 sources triggers a warning and is listed (the additive model assumes one source per donor).
  The 95th percentile of the null is printed for information only (healthy-source heterogeneity; it does not predict reliability).

Calibration uses leave-one-source-out contrasts between healthy donors.
  Pseudobulk normalization: see data.log_cpm (CPM, 30% detection filter, log2(CPM+1)).
  π₁: Storey estimator, λ = 0.5: π₁ = max(0, 1 − #{p>λ}/(m(1−λ))), finite p only.
  Test: donor-level Welch t (scipy ttest_ind equal_var=False).
  Qualifying healthy source: a source with ≥5 healthy donors in the same stratum (tissue, cell type); the disease's sources are excluded; ≥3 are needed.
  Sham-contrast null: each qualifying healthy source vs the pooled remaining qualifying healthy sources → null π₁; 95th percentile by numpy linear interpolation.
  τ_g: per-gene SD (ddof=1) of the sham-contrast effects (source mean − pool mean), k = number of qualifying sources, k − 1 degrees of freedom.
       Three kinds of shrinkage (--tau-shrink):
       eb (empirical Bayes): limma fitFDist/squeezeVar, prior degrees of freedom d0 and prior variance s0² estimated from the data,
            τ² ← ((k−1)·τ² + d0·s0²) / (k − 1 + d0), as limma's squeezeVar (no covariates, not robust).
       fixed (default; the setting used in the paper): τ² ← (4·median(τ²) + (k−1)·τ²) / (4 + k − 1).
       none: raw τ.
  Nested contrast: affected samples vs all healthy samples outside the disease's sources; β = difference of means, se² = Welch variance (ddof=1),
       z_g = β_g / √(se_g² + τ_g²), |z| > 2.58 counts as a calibrated call.
Counting: whether a source qualifies or is crossed, and the ≥5 affected donors of a confounded contrast, are counted on deduplicated donors
(rows and donors agree whenever each donor has one row per stratum, as in every input of the paper).
Several rows of one donor in the same stratum (source, disease, tissue, cell type) are averaged to one profile before any test.
"""
import json, sys, warnings
import numpy as np, pandas as pd
from scipy import stats, special

from . import NAME, VERSION
from .graph import (design_graph, crossed_sources, tier_of, single_source_neff, connection_of, donor_tab, refines_disease, multi_source_donors,
                    NEFF_INFER, MIN_DONORS, RHO_REJECT, T_INF, T_DESC, T_CAL, T_UNREAD, TIERS,
                    final_tier, CONS_AGREE, CONS_NOT, CONS_UNTESTABLE, CONS_ONE, CONS_OFF, CONS_NA)
from .data import log_cpm, load_pair, meta_frame, add_table_args

STOREY_LAMBDA = 0.5
Z_CALL = 2.58
MIN_NULL_SOURCES = 3       # the null needs at least 3 qualifying healthy sources
TAU_PRIOR_DF_FIXED = 4     # prior degrees of freedom for --tau-shrink fixed
TAU_SHRINK = ('eb', 'fixed', 'none')
DEFAULT_EXCL_CT = ('unknown', 'NA', 'nan', '')

RHO_SPLITS = 50           # halvings for the consistency ρ
RHO_CEILING = 0.2         # only source pairs whose two ceilings are both > 0.2 enter ρ
REPORT_CAL, REPORT_NOTHING = 'calibrated statistic', 'nothing'
HET_LABEL = 'healthy-source heterogeneity (informational; does not predict reliability)'

# Numbers from the paper (Results, Table 1, Extended Data Fig. 10 and Supplementary Table 1g)
PAPER_FACTS = (
    'With a source\'s own healthy donors as a pseudo-disease, the median fraction of genes called fell from 3.7-47% (naive) '
    'to 0.05-3.2% (calibrated) across four atlases, the brain cohorts and a held-out blood cohort (Table 1).',
    'The calibrated statistic still called up to 30% of genes in one lupus cohort and in two neuronal cell classes of one brain '
    'cohort: it cannot detect a deviation peculiar to the disease source.',
    'Across four atlases, calibration shortened the median gene list from 785-6,519 genes to 109-245, and kept established disease genes '
    '(interferon-stimulated genes in lupus blood, SPP1 in pulmonary fibrosis).',
    'The cost is sensitivity: with a planted effect, the share of planted genes found fell from 28-52% to 8-31%.',
)


# Statistical primitives
def pi1(p, lam=STOREY_LAMBDA):
    p = p[np.isfinite(p)]
    return float(max(0.0, 1 - (p > lam).mean() / (1 - lam))) if len(p) else np.nan


def welch_p(A, B):
    with warnings.catch_warnings(), np.errstate(all='ignore'):
        warnings.simplefilter('ignore')
        return stats.ttest_ind(A, B, equal_var=False, axis=0)[1]


# Variance moderation (limma's algorithm, no covariates, not robust).
# Before changing these two functions, run neff selftest, which compares them with stored reference values.
def trigamma_inverse(x):
    x = np.asarray(x, float)
    if x > 1e7: return 1 / np.sqrt(x)
    if x < 1e-6: return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y); dif = tri * (1 - tri / x) / special.polygamma(2, y); y = y + dif
        if np.max(-dif / y) < 1e-8: break
    return float(y)


def squeeze_var(var, df):
    """limma::squeezeVar (no covariates, not robust). Returns the posterior variance, d0, s0²."""
    x = np.maximum(var, 0); m = np.median(x); m = m if m > 0 else 1.0; x = np.maximum(x, 1e-5 * m)
    z = np.log(x); e = z - special.digamma(df / 2) + np.log(df / 2); emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2)
    if evar > 0:
        d0 = 2 * trigamma_inverse(evar); s0 = np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))
        post = (df * var + d0 * s0) / (df + d0)
    else:
        d0 = np.inf; s0 = np.exp(emean); post = np.full_like(var, s0)
    return post, d0, s0


def shrink_tau(tau_raw, k, method='fixed'):
    """τ_raw: per-gene SD of the sham-contrast effects (k sources, k − 1 degrees of freedom). Returns (τ, dict of prior parameters)."""
    if method == 'none':
        return tau_raw, dict(prior_df=0.0, prior_var=np.nan)
    if method == 'fixed':
        med = float(np.median(tau_raw ** 2))
        tau = np.sqrt((TAU_PRIOR_DF_FIXED * med + (k - 1) * tau_raw ** 2) / (TAU_PRIOR_DF_FIXED + k - 1))
        return tau, dict(prior_df=float(TAU_PRIOR_DF_FIXED), prior_var=med)
    if method == 'eb':
        post, d0, s0 = squeeze_var(tau_raw ** 2, k - 1)
        return np.sqrt(post), dict(prior_df=float(d0), prior_var=float(s0))
    raise ValueError(f'--tau-shrink must be one of {TAU_SHRINK}')


def sham_null(L, norm, ok_sources, exclude, tau_shrink='fixed'):
    """Sham-contrast null from healthy sources. norm: healthy sample table (index = row numbers of L, column src).
    Returns dict(pi1s, q95, tau, tau_raw, sources, prior_df, prior_var), or None (fewer than 3 qualifying sources)."""
    ok_b = [s for s in ok_sources if s not in exclude]
    if len(ok_b) < MIN_NULL_SOURCES: return None
    X = {s: norm.index.values[norm.src.values == s] for s in ok_b}
    null, eff = [], []
    for s in ok_b:
        O = np.concatenate([X[o] for o in ok_b if o != s])
        null.append(pi1(welch_p(L[X[s]], L[O]))); eff.append(L[X[s]].mean(0) - L[O].mean(0))
    tau_raw = np.vstack(eff).std(0, ddof=1)
    tau, prior = shrink_tau(tau_raw, len(eff), tau_shrink)
    return dict(pi1s=np.array(null), q95=float(np.percentile(null, 95)), tau=tau, tau_raw=tau_raw, sources=ok_b, **prior)


def nested_contrast(L, D, No, null):
    v = pi1(welch_p(L[D], L[No]))
    beta = L[D].mean(0) - L[No].mean(0)
    se = np.sqrt(L[D].var(0, ddof=1) / len(D) + L[No].var(0, ddof=1) / len(No))
    z = beta / np.sqrt(se ** 2 + null['tau'] ** 2)
    return dict(pi1=v, pct_in_null=float((null['pi1s'] < v).mean()), exceeds_null=bool(v > null['q95']),
                beta=beta, se=se, z=z, n_calls=int((np.abs(z) > Z_CALL).sum()))


# Between-source consistency ρ (additivity test)
def _cos(a, b):
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float(a @ b / (na * nb)) if na > 0 and nb > 0 else np.nan


def consistency_rho(L, m, dis, normal, sources, n_split=RHO_SPLITS, ceiling=RHO_CEILING, seed=20261022):
    """Paper, Methods, agreement between sources: within each source, affected and healthy donors are each split into disjoint donor halves
    n_split times, ρ = median cos(a₁, b₁) / √(median cos(a₁, a₂) · median cos(b₁, b₂)); only source pairs whose two ceilings are both > ceiling
    are counted, and the unit's ρ = the median over those pairs. Donors are split by identifier; the rows of the donors in each half are averaged
    (with --rho-tissue a donor sampled in two pooled tissues contributes both rows).
    Returns (ρ or nan, list of pairs)."""
    rng = np.random.default_rng(seed); halves, ceil = {}, {}
    for s in sources:
        D_ = m[(m.disease == dis) & (m.src == s)]; N_ = m[(m.disease == normal) & (m.src == s)]
        dd, nn = D_.donor.unique(), N_.donor.unique(); hs = []
        for _ in range(n_split):
            pd_, pn_ = rng.permutation(dd), rng.permutation(nn); hd, hn = len(pd_) // 2, len(pn_) // 2
            e1 = L[D_.index.values[D_.donor.isin(pd_[:hd]).values]].mean(0) - L[N_.index.values[N_.donor.isin(pn_[:hn]).values]].mean(0)
            e2 = L[D_.index.values[D_.donor.isin(pd_[hd:]).values]].mean(0) - L[N_.index.values[N_.donor.isin(pn_[hn:]).values]].mean(0)
            hs.append((e1, e2))
        halves[s] = hs; ceil[s] = float(np.median([_cos(x, y) for x, y in hs]))
    pairs = []
    for i, a in enumerate(sources):
        for b in sources[i + 1:]:
            x = float(np.median([_cos(halves[a][r][0], halves[b][r][0]) for r in range(n_split)]))
            rho = x / np.sqrt(ceil[a] * ceil[b]) if ceil[a] > 0 and ceil[b] > 0 else np.nan
            pairs.append(dict(a=a, b=b, ceil_a=ceil[a], ceil_b=ceil[b], cross=x, rho=rho,
                              kept=bool(ceil[a] > ceiling and ceil[b] > ceiling)))
    kept = [p['rho'] for p in pairs if p['kept'] and np.isfinite(p['rho'])]
    return (float(np.median(kept)) if kept else np.nan), pairs


# Grading of one unit
def disease_rho(L, meta, normal, min_donors, excl=(), targets=None):
    """The consistency of each disease as graded in the paper: the median rho over every eligible pair of sources in every tissue and cell type.
    Returns {disease: (rho, number of pairs)}; diseases without an eligible pair are absent."""
    K = {}
    for (ti, ct), m in meta.groupby(['tissue', 'ct']):
        if str(ct) in excl: continue
        tab = donor_tab(m)
        for dis in m.disease.unique():
            if dis == normal or (targets is not None and dis not in targets): continue
            cr = crossed_sources(tab, dis, normal, min_donors)
            if len(cr) >= 2: K.setdefault(dis, []).extend(p['rho'] for p in consistency_rho(L, m, dis, normal, cr)[1] if p['kept'] and np.isfinite(p['rho']))
    return {d: (float(np.median(v)), len(v)) for d, v in K.items() if v}


def grade_unit(L, m, dis, normal, g, n_direct, cr, unreadable=False, rho_check=True, shared=None, single=None):
    """Design tier, consistency status and final tier of one unit: the single grading path of `estimate` and `calibrate`.
    g: the unit's entry of design_graph; n_direct: number of sources holding both groups; cr: those with enough donors a side for rho.
    shared: (rho, pairs) of the disease over all its tissues and cell types (disease_rho); without it the unit is tested on its own.
    single: n_eff of the best single source (single_source_neff); adequate without shown agreement needs it to reach 40."""
    dt = tier_of(g, unreadable); rho, kept = np.nan, 0
    if dt not in (T_INF, T_DESC): cons = CONS_NA
    elif shared is not None: rho, kept = shared; cons = CONS_NOT if rho <= RHO_REJECT else CONS_AGREE
    elif n_direct == 1: cons = CONS_ONE
    elif len(cr) < 2: cons = CONS_UNTESTABLE
    elif not rho_check: cons = CONS_OFF
    else:
        rho, pairs = consistency_rho(L, m, dis, normal, cr); kept = sum(p['kept'] for p in pairs)
        cons = CONS_UNTESTABLE if not np.isfinite(rho) else CONS_NOT if rho <= RHO_REJECT else CONS_AGREE
    return dict(design_tier=dt, consistency=cons, consistency_rho=rho, consistency_pairs=kept, n_eff_single=single, tier=final_tier(dt, cons, single))


def judge(m, L, dis, normal, min_donors, tau_shrink='fixed', unreadable=False, rho_check=True, shared=None):
    """m: sample table of one stratum (index = row numbers of L; columns donor, disease, src). Returns (tier dict, nested-contrast result or None)."""
    norm = m[m.disease == normal]; md = m[m.disease == dis]
    tab = donor_tab(m)
    g = design_graph(tab, normal).get(dis, dict(connected=False, neff_graph=0.0, neff_direct=0.0, degree=0, loo_connected=None))
    direct = crossed_sources(tab, dis, normal, 1); cr = crossed_sources(tab, dis, normal, min_donors)
    r = dict(disease=dis, sources=';'.join(sorted(map(str, md.src.unique()))), n_affected_donors=int(md.donor.nunique()),
             design=connection_of(g), n_eff=g['neff_graph'], n_eff_direct=g['neff_direct'],
             loo_connected=g['loo_connected'], degree=g['degree'], direct_sources=';'.join(map(str, direct)),
             crossed_sources=';'.join(map(str, cr)), consistency_rho=np.nan, consistency_pairs=0, report=None,
             tau_shrink=None, null_n=0, null_sources='', null_median=np.nan, null_p95=np.nan, tau_prior_df=np.nan,
             tau_prior_var=np.nan, nested_pi1=np.nan, pct_in_null=np.nan, exceeds_null=None, n_calibrated_calls=None)
    single = single_source_neff(tab, dis, normal)
    gr = grade_unit(L, m, dis, normal, g, len(direct), cr, unreadable, rho_check, shared, single); r.update(gr); tier, rho = gr['tier'], gr['consistency_rho']
    if tier == T_UNREAD:
        r.update(tier=T_UNREAD, reason='the source column was declared a clinical grouping (--batch-is-clinical): no source recorded, not graded; supply the source with --source')
        return r, None
    if tier in (T_INF, T_DESC):
        ns = ', '.join(f'{s} ({tab[s][dis]} v {tab[s][normal]})' for s in direct[:8]) + (f' and {len(direct) - 8} more' if len(direct) > 8 else '')
        if gr['design_tier'] == T_INF:
            reason = (f'direct edges in {len(direct)} source(s) [{ns}]; direct n_eff {g["neff_direct"]:.1f} >= {NEFF_INFER:.0f}: '
                      f'aggregate to donors and estimate within source with the source as a covariate')
            if np.isfinite(rho) or (len(cr) >= 2 and rho_check):
                if not np.isfinite(rho):
                    reason += f'; between-source consistency not testable ({len(cr)} sources with {min_donors} a side, no pair with both ceilings > {RHO_CEILING})'
                elif gr['consistency'] == CONS_NOT:
                    reason = (f'direct n_eff {g["neff_direct"]:.1f} >= {NEFF_INFER:.0f}, but the sources were not shown to agree on the disease effect '
                              f'(rho {rho:.2f} <= {RHO_REJECT} over {r["consistency_pairs"]} pair(s)): read as limited, with the result of each source')
                else:
                    reason += f'; between-source consistency rho {rho:.2f} over {r["consistency_pairs"]} pair(s)'
            elif len(cr) >= 2:
                reason += f'; {len(cr)} sources hold {min_donors} a side: check their consistency (rho)'
            if tier == T_DESC and gr['consistency'] != CONS_NOT:
                reason = (f'direct n_eff {g["neff_direct"]:.1f} >= {NEFF_INFER:.0f} over {len(direct)} source(s), but no single source reaches '
                          f'{NEFF_INFER:.0f} (largest {single:.1f}) and the sources were not shown to agree (consistency {gr["consistency"]}): '
                          f'read as limited, with the result of each source')
        else:
            reason = (f'direct edges in {len(direct)} source(s) [{ns}]; direct n_eff {g["neff_direct"]:.1f} < {NEFF_INFER:.0f}: '
                      f'estimate within source with the source as a covariate and read the result as limited')
        r.update(tier=tier, reason=reason)
        return r, None
    # confounded: no direct edge (connected only through other diseases, or disconnected). Affected samples vs healthy samples outside the disease's sources; the null excludes the disease's sources
    B = set(md.src.unique())
    per = norm.groupby('src').donor.nunique(); ok = per[per >= min_donors].index.tolist()
    k = len([s for s in ok if s not in B])
    D = md.index.values; No = norm.index.values[~norm.src.isin(B).values]
    head = 'disconnected (n_eff = 0)' if not g['connected'] else f'connected to healthy donors only through other diseases (n_eff {g["neff_graph"]:.1f})'
    if k < MIN_NULL_SOURCES:
        r.update(tier=T_CAL, report=REPORT_NOTHING,
                 reason=f'{head}; no sham-contrast null: {k} healthy source(s) with >= {min_donors} donors outside the '
                        f'disease source(s), {MIN_NULL_SOURCES} needed; report nothing')
        return r, None
    if r['n_affected_donors'] < min_donors:
        r.update(tier=T_CAL, report=REPORT_NOTHING, reason=f'{head}; fewer than {min_donors} affected donors in this cell type; report nothing')
        return r, None
    null = sham_null(L, norm, ok, B, tau_shrink)
    res = nested_contrast(L, D, No, null); res['null'] = null
    r.update(tier=T_CAL, report=REPORT_CAL, tau_shrink=tau_shrink, null_n=len(null['pi1s']), null_sources=';'.join(map(str, null['sources'])),
             null_median=float(np.median(null['pi1s'])), null_p95=null['q95'], tau_prior_df=null['prior_df'],
             tau_prior_var=null['prior_var'], nested_pi1=res['pi1'], pct_in_null=res['pct_in_null'],
             exceeds_null=res['exceeds_null'], n_calibrated_calls=res['n_calls'],
             reason=f'{head}; pi1 {res["pi1"]:.2f} lies above {res["pct_in_null"]:.0%} of {len(null["pi1s"])} sham contrasts; '
                    f'calibrated z = beta/sqrt(se^2 + tau^2) for every gene, {res["n_calls"]} with |z| > {Z_CALL}; '
                    f'exploratory, no naive calls')
    return r, res


def run(meta, L, genes, normal='normal', min_donors=MIN_DONORS, targets=None, exclude_ct=(), withhold_own=False, want_genes=False,
        tau_shrink='fixed', unreadable=False, rho_check=True):
    """meta: standard columns donor/disease/src/ct/tissue, rows aligned with L (index 0..n-1). Returns (rows per unit, list of per-gene tables).
    unreadable: True when the source column was declared a clinical grouping (--batch-is-clinical), so no source is recorded
    and every record is reported as not graded."""
    excl = set(DEFAULT_EXCL_CT) | set(exclude_ct or [])
    rows, generows = [], []
    Mr = meta.assign(tissue=meta['rho_tissue']) if 'rho_tissue' in meta.columns else meta   # --rho-tissue: tissues pooled for rho only
    R_ = disease_rho(L, Mr, normal, min_donors, excl, targets) if rho_check and not withhold_own and not unreadable else {}
    for (ti, ct), m in meta.groupby(['tissue', 'ct']):
        if str(ct) in excl: continue
        for dis in sorted(d for d in m.disease.unique() if d != normal and (targets is None or d in targets)):
            if withhold_own:
                # simulate the paper's evaluation: the user has only source b's affected donors and other sources' healthy donors (b's own healthy donors and other sources' donors with the same disease are removed)
                units = [(b, m[~((m.disease == normal) & (m.src == b)) & ~((m.disease == dis) & (m.src != b))])
                         for b in sorted(m[m.disease == dis].src.unique())]
            else:
                units = [(None, m)]
            for b, mm in units:
                r, res = judge(mm, L, dis, normal, min_donors, tau_shrink, unreadable, rho_check, R_.get(dis))
                r = dict(tissue=ti, cell_type=ct, **r)
                if b is not None: r['evaluated_source'] = b
                rows.append(r)
                if want_genes and res is not None:
                    G = dict(tissue=ti, cell_type=ct, disease=dis, sources=r['sources'])
                    if b is not None: G['evaluated_source'] = b
                    generows.append(pd.DataFrame(dict(**G, gene=genes, beta=res['beta'], se=res['se'], tau=res['null']['tau'],
                                                      z=res['z'], call=np.abs(res['z']) > Z_CALL)))
    return rows, generows


def merge_repeated_rows(meta, L, key=('donor', 'src', 'disease', 'tissue', 'ct')):
    """Several rows of one donor in one stratum (repeated biopsies, technical replicates): averaged to one profile per donor, with a notice.
    Inputs with one row per donor and stratum are returned unchanged."""
    key = list(key)
    if not meta.duplicated(key).any(): return meta, L
    g = meta.groupby(key, sort=False).ngroup().values; k = int(g.max()) + 1
    M = np.zeros((k, L.shape[1])); np.add.at(M, g, L); M /= np.bincount(g, minlength=k)[:, None]
    out = meta.drop_duplicates(key).reset_index(drop=True)
    print(f'  {len(meta) - k} row(s) repeat a donor within a stratum (same source, disease, tissue and cell type): '
          f'averaged to one profile per donor ({k} profiles)')
    return out, M


def add_rho_tissue(meta, T, a):
    """--rho-tissue: a column that groups tissues for the consistency test only; n_eff and tiers still use --tissue."""
    if getattr(a, 'rho_tissue', None):
        if a.rho_tissue not in T.columns: sys.exit(f'column "{a.rho_tissue}" (--rho-tissue) missing from the sample table')
        meta['rho_tissue'] = T.loc[meta.index, a.rho_tissue].astype(str).values


def cmd_calibrate(a):
    if a.selftest:
        from .selftest import selftest
        sys.exit(0 if selftest() else 1)
    if not a.counts: sys.exit(f'usage: {NAME} calibrate <counts> [<sample table>] (see --help)')
    C, T = load_pair(a.counts, a.table, a)
    meta = meta_frame(T, a); add_rho_tissue(meta, T, a)
    S = C.loc[meta.index].values
    if a.normalized: L = np.asarray(S, dtype=np.float64); genes = C.columns.values
    else: L, det = log_cpm(S); genes = C.columns.values[det]
    meta = meta.reset_index(drop=True)
    meta, L = merge_repeated_rows(meta, L)
    unreadable = bool(a.batch_is_clinical); refines = refines_disease(meta, 'src', 'disease', a.normal)
    multi = multi_source_donors(meta, 'src', 'donor', 'disease')
    print(f'\n{NAME} calibrate | samples {len(meta):,} | donors {meta.donor.nunique():,} | genes kept {len(genes):,} | '
          f'sources {meta.src.nunique()} | healthy label "{a.normal}" | tau shrinkage {a.tau_shrink}')
    rows, generows = run(meta, L, genes, a.normal, a.min_donors, set(a.disease_label) if a.disease_label else None,
                         a.exclude_cell_types, a.withhold_own_controls, bool(a.genes_out), a.tau_shrink, unreadable)
    report(rows, a)
    if refines and not unreadable:
        print('\n? Every level of the source column holds a single disease label. That is a fully nested design if the levels are '
              'processing units, and gives no source at all if they are clinical groups (severity, cohort by status); the table cannot tell '
              'which. If they are clinical groups, rerun with --batch-is-clinical.')
    if multi:
        lst = '; '.join(f'{d} ({", ".join(v)})' for d, v in list(multi.items())[:20]) + (f'; and {len(multi) - 20} more' if len(multi) > 20 else '')
        print(f'\n! {len(multi)} donor(s) appear in more than one source: {lst}. The design graph assumes one source per donor; '
              f'direct-edge n_eff counts such donors in every source that holds them. Check that donor IDs are unique across studies; then assign each '
              f'to one source, or treat the sources that share donors as one.')
    if a.json:
        json.dump(dict(tool=NAME, version=VERSION, neff_scale='4/R_eff', neff_adequate_threshold=NEFF_INFER, tiers=list(TIERS),
                       tau_shrink=a.tau_shrink, z_call=Z_CALL, min_donors=a.min_donors, min_null_sources=MIN_NULL_SOURCES,
                       null_p95_meaning=HET_LABEL, withhold_own_controls=bool(a.withhold_own_controls),
                       paper_evaluation=list(PAPER_FACTS), not_graded_no_source=bool(unreadable), source_refines_disease=bool(refines),
                       multi_source_donors=multi, rho_reject=RHO_REJECT,
                       units=[{k: _clean(v) for k, v in r.items()} for r in rows]), open(a.json, 'w'), indent=1)
        print(f'machine-readable output written to {a.json}')
    if a.genes_out:
        cols = ['tissue', 'cell_type', 'disease', 'sources', 'gene', 'beta', 'se', 'tau', 'z', 'call']
        G = pd.concat(generows, ignore_index=True) if generows else pd.DataFrame(columns=cols)
        G.to_csv(a.genes_out, sep='\t', index=False)
        print(f'per-gene calibrated table ({len(G):,} rows; every "confounded" unit) written to {a.genes_out}')
    return rows


def _clean(v):
    if isinstance(v, (np.floating, float)): return None if not np.isfinite(v) else float(v)
    if isinstance(v, np.integer): return int(v)
    if isinstance(v, np.bool_): return bool(v)
    return v


def _fmt(x, f='{:.2f}'):
    return '-' if x is None or (isinstance(x, float) and not np.isfinite(x)) else f.format(x)


def report(rows, a):
    if not rows:
        print('\nno (disease, cell type) unit to grade (check --disease, --normal and the cell-type column)'); return
    W = 132
    print('\n' + '=' * W)
    print(f'{"tier":17s} {"disease":28s} {"cell type":30s} {"design":13s} {"direct":>6s} {"graph":>6s} {"pi1":>5s} {"%null":>5s} '
          f'{"calls":>5s} {"het p95":>7s}  reason')
    print('=' * W)
    for r in rows:
        ct = (f'{r["tissue"]}/' if r['tissue'] else '') + str(r['cell_type'])
        if 'evaluated_source' in r: ct = f'{ct} [{r["evaluated_source"]}]'
        tier = r['tier'] + (': none' if r.get('report') == REPORT_NOTHING else '')
        print(f'{tier:17s} {r["disease"][:28]:28s} {ct[:30]:30s} {r["design"]:13s} {r["n_eff_direct"]:6.1f} {r["n_eff"]:6.1f} '
              f'{_fmt(r["nested_pi1"]):>5s} {_fmt(r["pct_in_null"], "{:.0%}"):>5s} {_fmt(r["n_calibrated_calls"], "{:d}"):>5s} '
              f'{_fmt(r["null_p95"]):>7s}  {r["reason"]}')
    R = pd.DataFrame(rows); cnt = R.tier.value_counts().to_dict()
    nn = int((R.get('report') == REPORT_NOTHING).sum()) if 'report' in R else 0
    print('\n' + '=' * W)
    print(f'Summary over {len(R)} (disease, cell type) unit(s): ' + ' | '.join(f'{t} {cnt.get(t, 0)}' for t in TIERS)
          + (f' (of the confounded, {nn} with nothing to report)' if nn else ''))
    print('=' * W)
    rc = R[(R.tier == T_CAL) & (R.get('report') == REPORT_CAL)] if 'report' in R else R.iloc[:0]
    if len(rc):
        print(f'"het p95" = 95th percentile of pi1 over the sham contrasts: {HET_LABEL}. '
              f'Median over the {len(rc)} confounded unit(s): {rc.null_p95.median():.2f}.')
    print(f"""How to read this (paper, Box 1). The tier is set by the design; an adequate contrast moves to limited when its sources are not shown to agree.
  "direct" is the n_eff of the direct edges, sources holding both affected and healthy donors (any number on each side).
  adequate           direct n_eff >= {NEFF_INFER:.0f}. Aggregate cells to donors and fit the source as a covariate; report n_eff.
                     Where two or more sources hold {a.min_donors} donors on each side, their disease effects are compared
                     (rho); rho <= {RHO_REJECT} moves the contrast to limited.
  limited            direct edges with n_eff below {NEFF_INFER:.0f}: the same estimate, read as limited.
  confounded         no direct edge (connected only through other diseases, or disconnected). Report pi1 against the
                     sham-contrast null and the calibrated z = beta/sqrt(se^2 + tau^2) (tau shrinkage: {a.tau_shrink}), calls at
                     |z| > {Z_CALL}, as exploratory (--genes-out writes z for every gene). Report nothing when fewer than
                     {MIN_NULL_SOURCES} healthy sources of >= {a.min_donors} donors lie outside the disease source, or fewer than
                     {a.min_donors} affected donors exist ("confounded: none").
  not graded         no tier: the only recorded batch column is the clinical group itself (declared with --batch-is-clinical);
                     take the source from the original study and pass it with --source.
What calibration does, in the paper's evaluation:""")
    for f in PAPER_FACTS: print('  - ' + f)
    if 'evaluated_source' in R.columns:
        print("  (--withhold-own-controls: each (disease, source) evaluated with the source's own healthy donors withheld, as in the paper.)")


def add_parser(sub):
    c = sub.add_parser('calibrate', help='per (disease, cell type) tier: adequate / limited / confounded (not graded without a source)')
    c.add_argument('counts', nargs='?', help='pseudobulk raw counts: genes x samples (or samples x genes) CSV/TSV/parquet, or .h5ad with obs')
    c.add_argument('table', nargs='?', help='sample table (CSV/TSV) with donor, disease, source [, cell_type]; optional for .h5ad')
    c.add_argument('--disease', dest='disease_label', nargs='*', default=None, help='target disease label(s); default all')
    c.add_argument('--normal', default='normal', help='healthy label (default "normal")')
    add_table_args(c)
    c.add_argument('--min-donors', type=int, default=MIN_DONORS)
    c.add_argument('--rho-tissue', default=None, help='column that groups tissues for the consistency test only (default: --tissue); '
                   'the paper pooled "lung" and "lung parenchyma" for rho while counting n_eff in each')
    c.add_argument('--normalized', action='store_true', help='matrix is already log2(CPM+1)-like; skip CPM, detection filter and log2')
    c.add_argument('--exclude-cell-types', nargs='*', default=None, help='cell-type labels to skip (always skipped: unknown, NA, nan)')
    c.add_argument('--tau-shrink', choices=TAU_SHRINK, default='fixed',
                   help='shrinkage of the between-source variance tau_g^2: fixed = 4 prior df toward the across-gene median '
                        "(default, the setting used in the paper); eb = empirical Bayes, prior df and variance "
                        "estimated from the data (limma's fitFDist); none = raw")
    c.add_argument('--withhold-own-controls', action='store_true',
                   help="evaluate every (disease, source) as an atlas user would see it, with the source's own healthy donors withheld")
    c.add_argument('--batch-is-clinical', action='store_true',
                   help='the source column is a clinical grouping: no source recorded, every contrast "not graded"')
    c.add_argument('--json', default=None)
    c.add_argument('--genes-out', default=None, help='TSV of per-gene calibrated statistics for every "confounded" unit')
    c.add_argument('--selftest', action='store_true', help='run the synthetic self-test and exit')
