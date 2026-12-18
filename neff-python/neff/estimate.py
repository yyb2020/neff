"""estimate subcommand: the within-source estimate for every contrast that has direct edges (tiers adequate and limited; Step 3 of the paper's Box 1,
"aggregate cells to donors, fit the source as a covariate, test and report").

For one (tissue, cell type, disease), with donors as the unit (several pseudobulk rows of one donor in one source are averaged):
  Direct source: a source holding ≥1 affected and ≥1 healthy donor. Only direct sources enter; a source holding one group only adds nothing
       to the estimate under the additive model (it is a dead end of the design graph) and is listed as unused.
  Model: y_ig = γ_{s(i),g} + β_g·x_i + ε_ig, x = 1 for affected donors (ordinary least squares on log2(CPM+1), source as a fixed effect).
       With Δ_s the difference of group means in source s and w_s = (1/a_s + 1/h_s)⁻¹ (a_s affected, h_s healthy donors):
       β = Σ_s w_s Δ_s / Σ_s w_s,   Var(β) = σ²/Σ_s w_s = 4σ²/n_eff,   because the direct-edge n_eff = 4 Σ_s w_s.
       The weights of the estimate are therefore the terms of n_eff, and its standard error is 2σ/√n_eff.
  Residual: RSS = Σ_s [within-group sum of squares + w_s (Δ_s − β)²], df = N − K − 1 (N donors in K direct sources); s² = RSS/df,
       se = √(s²/Σ w_s), t = β/se on df degrees of freedom, two-sided p, Benjamini–Hochberg q within the unit.
       Many small sources of 1 v 1 are a paired (block) design and are handled by the same formulae.
  Between-source heterogeneity (K ≥ 2 and N − 2K ≥ 1): F = [Σ_s w_s (Δ_s − β)² / (K − 1)] / [within-group SS / (N − 2K)], p from F(K − 1, N − 2K).
       It tests the source × disease interaction per gene; the unit-level consistency ρ of Box 1 is computed here and in `neff calibrate` by the
       same function (calibrate.grade_unit), so at the default settings the two commands give the same tier.
  Comparison without the source: all affected against all healthy donors of the stratum, sources ignored (donor-level Welch t), the estimate a
       user obtains when the source is left out. Reported next to the within-source estimate: calls at the same q, and the fraction of its top
       100 genes (smallest p) that the within-source estimate confirms (same sign and p < 0.01), as for the pooled test in the paper.
A contrast without a direct edge (tier confounded) has no within-source estimate; it is listed and left to `neff calibrate`.
"""
import json, sys, warnings
import numpy as np, pandas as pd
from scipy import stats

from . import NAME, VERSION
from .graph import design_graph, donor_tab, crossed_sources, single_source_neff, multi_source_donors, NEFF_INFER, RHO_REJECT, MIN_DONORS, T_INF, T_DESC, T_CAL, CONS_NOT
from .calibrate import grade_unit, disease_rho, add_rho_tissue, merge_repeated_rows
from .data import log_cpm, load_pair, meta_frame, add_table_args

DEFAULT_EXCL_CT = ('unknown', 'NA', 'nan', '')
TOP_K = 100               # the pooled test's top genes checked against the within-source estimate
P_CONFIRM = 0.01          # within-source p below which (with the same sign) a pooled top gene counts as confirmed


def bh(p):
    """Benjamini–Hochberg q values; non-finite p stay NaN."""
    p = np.asarray(p, float); q = np.full(p.shape, np.nan); ok = np.isfinite(p); m = int(ok.sum())
    if m == 0: return q
    o = np.argsort(p[ok]); r = p[ok][o] * m / np.arange(1, m + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty(m); out[o] = np.minimum(r, 1.0); q[ok] = out
    return q


def donor_means(L, m, dis, normal):
    """Collapse the rows of one stratum to (donor, source, group) means. Returns (Y, table with columns donor, src, x) where x = 1 for affected."""
    mm = m[m.disease.isin([dis, normal])]
    keys = mm.donor.astype(str) + '\x1f' + mm.src.astype(str) + '\x1f' + mm.disease.astype(str)
    codes, uniq = pd.factorize(keys.values)
    Y = np.zeros((len(uniq), L.shape[1])); np.add.at(Y, codes, L[mm.index.values]); Y /= np.bincount(codes)[:, None]
    parts = [u.split('\x1f') for u in uniq]
    return Y, pd.DataFrame(dict(donor=[p[0] for p in parts], src=[p[1] for p in parts], x=[int(p[2] == dis) for p in parts]))


def within_source_fit(L, m, dis, normal='normal'):
    """The within-source estimate of one unit. m: sample table of the stratum (index = row numbers of L; columns donor, disease, src).
    Returns None when no source holds both groups; otherwise a dict with per-gene arrays beta, se, t, p, q, het_p, pooled_beta, pooled_p, pooled_q,
    per-source differences (by_source: {source: Δ_s}) and the design (sources: [(source, a, h, w)], unused: [(source, a, h)], N, K, df, sum_w)."""
    Y, D = donor_means(L, m, dis, normal)
    used, unused, by = [], [], {}
    num = np.zeros(L.shape[1]); ssw = np.zeros(L.shape[1]); W = 0.0
    for s, g in D.groupby('src', sort=True):
        A = Y[g.index.values[g.x.values == 1]]; H = Y[g.index.values[g.x.values == 0]]
        if len(A) == 0 or len(H) == 0:
            unused.append((s, len(A), len(H))); continue
        w = 1.0 / (1.0 / len(A) + 1.0 / len(H)); d = A.mean(0) - H.mean(0)
        ssw += ((A - A.mean(0)) ** 2).sum(0) + ((H - H.mean(0)) ** 2).sum(0)
        num += w * d; W += w; by[s] = d; used.append((s, len(A), len(H), w))
    if not used: return None
    K = len(used); N = int(sum(a + h for _, a, h, _ in used)); beta = num / W
    ssb = sum(w * (by[s] - beta) ** 2 for s, _, _, w in used) if K > 1 else np.zeros_like(beta)
    df = N - K - 1; out = dict(beta=beta, by_source=by, sources=used, unused=unused, N=N, K=K, df=df, sum_w=W)
    with np.errstate(all='ignore'):
        if df >= 1:
            s2 = (ssw + ssb) / df; se = np.sqrt(s2 / W); t = beta / se; p = 2 * stats.t.sf(np.abs(t), df)
        else:
            se = np.full_like(beta, np.nan); t = se.copy(); p = se.copy()
        if K >= 2 and N - 2 * K >= 1:
            F = (ssb / (K - 1)) / (ssw / (N - 2 * K)); het_p = stats.f.sf(F, K - 1, N - 2 * K)
        else:
            het_p = np.full_like(beta, np.nan)
        A = Y[D.x.values == 1]; H = Y[D.x.values == 0]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            pooled_p = stats.ttest_ind(A, H, equal_var=False, axis=0)[1] if min(len(A), len(H)) >= 2 else np.full_like(beta, np.nan)
    out.update(se=se, t=t, p=p, q=bh(p), het_p=het_p, pooled_beta=A.mean(0) - H.mean(0), pooled_p=pooled_p, pooled_q=bh(pooled_p),
               n_affected=int(len(A)), n_healthy=int(len(H)), donors=D)
    return out


def summarize(fit, alpha):
    """Unit-level numbers: calls within source and without the source, and how many of the latter's top genes the former confirms."""
    r = dict(n_sources=fit['K'], n_donors=fit['N'], df=fit['df'], n_eff_from_weights=4 * fit['sum_w'],
             calls=int(np.nansum(fit['q'] < alpha)), pooled_calls=int(np.nansum(fit['pooled_q'] < alpha)),
             pooled_donors=fit['n_affected'] + fit['n_healthy'], het_genes=int(np.nansum(bh(fit['het_p']) < alpha)) if np.isfinite(fit['het_p']).any() else None)
    ok = np.isfinite(fit['pooled_p']) & np.isfinite(fit['p'])
    if ok.sum() >= TOP_K:
        idx = np.where(ok)[0][np.argsort(fit['pooled_p'][ok])[:TOP_K]]
        r['pooled_top_confirmed'] = float(np.mean((np.sign(fit['pooled_beta'][idx]) == np.sign(fit['beta'][idx])) & (fit['p'][idx] < P_CONFIRM)))
        r['pooled_top_same_sign'] = float(np.mean(np.sign(fit['pooled_beta'][idx]) == np.sign(fit['beta'][idx])))
    else:
        r['pooled_top_confirmed'] = None; r['pooled_top_same_sign'] = None
    return r


def run(meta, L, genes, normal='normal', targets=None, exclude_ct=(), alpha=0.05, want_genes=False, want_design=False, by_source=False, rho_check=True):
    """meta: standard columns donor/disease/src/ct/tissue, rows aligned with L (index 0..n-1). Returns (unit rows, per-gene tables, design tables)."""
    excl = set(DEFAULT_EXCL_CT) | set(exclude_ct or []); rows, generows, designrows = [], [], []
    Mr = meta.assign(tissue=meta['rho_tissue']) if 'rho_tissue' in meta.columns else meta   # --rho-tissue: tissues pooled for rho only
    R_ = disease_rho(L, Mr, normal, MIN_DONORS, excl, targets) if rho_check else {}
    for (ti, ct), m in meta.groupby(['tissue', 'ct']):
        if str(ct) in excl: continue
        tab = donor_tab(m); graph = design_graph(tab, normal, loo=False)
        for dis in sorted(d for d in m.disease.unique() if d != normal and (targets is None or d in targets)):
            g = graph.get(dis, dict(connected=False, neff_graph=0.0, neff_direct=0.0))
            gr = grade_unit(L, m, dis, normal, g, len(crossed_sources(tab, dis, normal, 1)), crossed_sources(tab, dis, normal, MIN_DONORS), rho_check=rho_check, shared=R_.get(dis),
                            single=single_source_neff(tab, dis, normal))
            tier = gr['tier']; r = dict(tissue=ti, cell_type=ct, disease=dis, n_eff_direct=g['neff_direct'], **gr)
            fit = within_source_fit(L, m, dis, normal) if tier in (T_INF, T_DESC) else None
            if fit is None:
                r.update(estimate=False, reason='no source holds both groups: no within-source estimate (see neff calibrate)')
                rows.append(r); continue
            r.update(estimate=True, sources='; '.join(f'{s} ({a} v {h})' for s, a, h, _ in fit['sources']),
                     unused_sources='; '.join(f'{s} ({a} v {h})' for s, a, h in fit['unused']), **summarize(fit, alpha))
            r['reason'] = ('within-source estimate with the source as a covariate' + ('' if tier == T_INF else f', read as limited: the sources were not shown to agree (rho {gr["consistency_rho"]:.2f}); report each source (--by-source)' if gr['consistency'] == CONS_NOT
                           else f', read as limited: no single source reaches {NEFF_INFER:.0f} and the sources were not shown to agree ({gr["consistency"]}); report each source (--by-source)' if gr['design_tier'] == T_INF else ', read as limited')
                           + ('' if fit['df'] >= 1 else '; no residual degrees of freedom, effect only'))
            rows.append(r)
            if want_genes:
                G = dict(tissue=ti, cell_type=ct, disease=dis, gene=genes, beta=fit['beta'], se=fit['se'], t=fit['t'], p=fit['p'], q=fit['q'],
                         het_p=fit['het_p'], pooled_beta=fit['pooled_beta'], pooled_p=fit['pooled_p'], pooled_q=fit['pooled_q'])
                if by_source: G.update({f'beta[{s}]': d for s, d in fit['by_source'].items()})
                generows.append(pd.DataFrame(G))
            if want_design:
                w = {s: x for s, _, _, x in fit['sources']}; D = fit['donors']
                designrows.append(pd.DataFrame(dict(tissue=ti, cell_type=ct, disease=dis, donor=D.donor, source=D.src,
                                                    group=np.where(D.x.values == 1, dis, normal), used=D.src.isin(w).values,
                                                    source_weight=[w.get(s, 0.0) for s in D.src])))
    return rows, generows, designrows


def _clean(v):
    if isinstance(v, (np.floating, float)): return None if not np.isfinite(v) else float(v)
    if isinstance(v, np.integer): return int(v)
    if isinstance(v, np.bool_): return bool(v)
    return v


def _fmt(x, f='{:.2f}'):
    return '-' if x is None or (isinstance(x, float) and not np.isfinite(x)) else f.format(x)


def report(rows, a):
    if not rows:
        print('\nno (disease, cell type) unit found (check --disease, --normal and the cell-type column)'); return
    W = 132
    print('\n' + '=' * W)
    print(f'{"tier":11s} {"disease":26s} {"cell type":28s} {"n_eff":>6s} {"src":>4s} {"donors":>6s} {"df":>4s} {"calls":>6s} | {"no source: calls":>16s} '
          f'{"top100 confirmed":>16s}  sources (affected v healthy)')
    print('=' * W)
    for r in rows:
        ct = (f'{r["tissue"]}/' if r['tissue'] else '') + str(r['cell_type'])
        if not r['estimate']:
            print(f'{r["tier"]:11s} {r["disease"][:26]:26s} {ct[:28]:28s} {r["n_eff_direct"]:6.1f} {"-":>4s} {"-":>6s} {"-":>4s} {"-":>6s} | {"-":>16s} {"-":>16s}  {r["reason"]}')
            continue
        print(f'{r["tier"]:11s} {r["disease"][:26]:26s} {ct[:28]:28s} {r["n_eff_direct"]:6.1f} {r["n_sources"]:4d} {r["n_donors"]:6d} {r["df"]:4d} '
              f'{r["calls"]:6d} | {r["pooled_calls"]:16d} {_fmt(r["pooled_top_confirmed"], "{:.0%}"):>16s}  {r["sources"][:70]}')
    R = pd.DataFrame(rows); E = R[R.estimate]
    print('=' * W)
    print(f'{len(E)} of {len(R)} unit(s) have a within-source estimate ({int((E.tier == T_INF).sum())} adequate, {int((E.tier == T_DESC).sum())} limited); '
          f'{int((~R.estimate).sum())} without a direct edge are left to {NAME} calibrate.')
    print(f"""How to read this (paper, Box 1, Step 3).
  The estimate compares affected and healthy donors inside each source that holds both and averages the sources with the weights
  (1/affected + 1/healthy)^-1, the terms of n_eff; its standard error is 2*sigma/sqrt(n_eff). Sources holding one group only are not used.
  "calls" = genes at q < {a.alpha} (Benjamini-Hochberg within the unit), with the source as a covariate.
  "no source: calls" = all affected and all healthy donors of the stratum compared with the source left out; "top100 confirmed" =
  fraction of that comparison's top {TOP_K} genes with the same sign and p < {P_CONFIRM} within source.
  adequate (n_eff >= {NEFF_INFER:.0f}): test and report. limited: the same estimate, reported with n_eff. Where sources disagree
  (rho <= {RHO_REJECT}, computed as in {NAME} calibrate; the per-gene column het_p tests it gene by gene), report each source's result (--by-source).
  For a count model, fit ~ source + disease on the donors of --design-out (rows with used = True).""")


def cmd_estimate(a):
    C, T = load_pair(a.counts, a.table, a)
    meta = meta_frame(T, a); add_rho_tissue(meta, T, a)
    S = C.loc[meta.index].values
    if a.normalized: L = np.asarray(S, dtype=np.float64); genes = C.columns.values
    else: L, det = log_cpm(S); genes = C.columns.values[det]
    meta = meta.reset_index(drop=True)
    meta, L = merge_repeated_rows(meta, L)   # one profile per donor and stratum before rho
    multi = multi_source_donors(meta, 'src', 'donor', 'disease')
    print(f'\n{NAME} estimate | samples {len(meta):,} | donors {meta.donor.nunique():,} | genes kept {len(genes):,} | '
          f'sources {meta.src.nunique()} | healthy label "{a.normal}"')
    rows, generows, designrows = run(meta, L, genes, a.normal, set(a.disease_label) if a.disease_label else None, a.exclude_cell_types,
                                     a.alpha, bool(a.genes_out), bool(a.design_out), a.by_source, not a.no_rho)
    report(rows, a)
    if multi:   # donors recorded in more than one source
        lst = '; '.join(f'{d} ({", ".join(v)})' for d, v in list(multi.items())[:20]) + (f'; and {len(multi) - 20} more' if len(multi) > 20 else '')
        print(f'\n! {len(multi)} donor(s) appear in more than one source: {lst}. The design graph assumes one source per donor; '
              f'direct-edge n_eff counts such donors in every source that holds them. Check that donor IDs are unique across studies; then assign each '
              f'to one source, or treat the sources that share donors as one.')
    if a.json:
        json.dump(dict(tool=NAME, version=VERSION, model='y ~ source + disease on donor-level log2(CPM+1); direct sources only', alpha=a.alpha,
                       top_k=TOP_K, p_confirm=P_CONFIRM, units=[{k: _clean(v) for k, v in r.items()} for r in rows]), open(a.json, 'w'), indent=1)
        print(f'machine-readable output written to {a.json}')
    if a.genes_out:
        G = pd.concat(generows, ignore_index=True) if generows else pd.DataFrame(columns=['tissue', 'cell_type', 'disease', 'gene', 'beta', 'se', 't', 'p', 'q'])
        G.to_csv(a.genes_out, sep='\t', index=False); print(f'per-gene within-source estimates ({len(G):,} rows) written to {a.genes_out}')
    if a.design_out:
        D = pd.concat(designrows, ignore_index=True) if designrows else pd.DataFrame(columns=['tissue', 'cell_type', 'disease', 'donor', 'source', 'group', 'used', 'source_weight'])
        D.to_csv(a.design_out, sep='\t', index=False); print(f'design ({len(D):,} donor rows; fit ~ source + disease on rows with used = True) written to {a.design_out}')
    return rows


def add_parser(sub):
    c = sub.add_parser('estimate', help='within-source estimate (source as a covariate) for every contrast with direct edges: tiers adequate and limited')
    c.add_argument('counts', help='pseudobulk raw counts: genes x samples (or samples x genes) CSV/TSV/parquet, or .h5ad with obs')
    c.add_argument('table', nargs='?', help='sample table (CSV/TSV) with donor, disease, source [, cell_type]; optional for .h5ad')
    c.add_argument('--disease', dest='disease_label', nargs='*', default=None, help='target disease label(s); default all')
    c.add_argument('--normal', default='normal', help='healthy label (default "normal")')
    add_table_args(c)
    c.add_argument('--normalized', action='store_true', help='matrix is already log2(CPM+1)-like; skip CPM, detection filter and log2')
    c.add_argument('--exclude-cell-types', nargs='*', default=None, help='cell-type labels to skip (always skipped: unknown, NA, nan)')
    c.add_argument('--alpha', type=float, default=0.05, help='q-value threshold for the calls counted in the report (default 0.05)')
    c.add_argument('--no-rho', action='store_true', help='skip the between-source consistency test; the single-source rule then also applies (adequate needs one source to reach n_eff 40 by itself)')
    c.add_argument('--rho-tissue', default=None, help='column that groups tissues for the consistency test only (default: --tissue)')
    c.add_argument('--by-source', action='store_true', help="add each source's own difference to --genes-out (columns beta[source])")
    c.add_argument('--genes-out', default=None, help='TSV of per-gene estimates: beta, se, t, p, q, het_p and the comparison without the source')
    c.add_argument('--design-out', default=None, help='TSV of the donors of each unit, their source, group, whether used and the source weight')
    c.add_argument('--json', default=None)
