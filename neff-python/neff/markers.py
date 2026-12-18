"""markers subcommand: comparisons between cell types (clusters), made within donors.

A comparison between two cell types is formed inside a donor, so whatever a source adds to both cell types of that donor cancels in the
difference; only the part of the source effect that differs between the cell types (source × cell type) remains. This holds when the cluster
and its reference come from the same donors. A cluster found mainly in the donors of a few sources is, in a pooled test, compared with
reference cells of other sources, and the source difference then enters in full. `neff markers` reports, for each cluster, how many donors
and sources hold the cluster together with its reference, and estimates the difference within donors.

For one tissue and one cluster A, with donors as the unit (the pseudobulk rows of one donor in one source and one cell type are averaged):
  Reference: by default the rest, the unweighted mean of the other cell types of the donor; or the cell types named with --reference.
  Design:
    within donors   donors hold A and the reference. d_i = y_iA − y_iR per donor; β = mean d_i, se = sd(d_i)/√n,
                    t on n − 1 degrees of freedom (the paired t-test; least squares with donor as a fixed effect), Benjamini–Hochberg q.
                    With fewer than --min-pairs such donors the same estimate is given and marked as resting on few donors.
                    Sources: Δ_s = mean d_i in source s. Heterogeneity between sources (K ≥ 2 sources, n − K ≥ 1):
                    F = [Σ_s n_s (Δ_s − β)² / (K − 1)] / [Σ_s Σ_i (d_i − Δ_s)² / (n − K)], the per-gene test of source × cell type.
                    Agreement between sources: for the top 100 genes, whether Δ_s has the sign of β in every source with ≥ --min-pairs
                    paired donors (given when there are two or more such sources).
    within sources  fewer than --min-pairs paired donors, and donors with A but without the reference sit in sources that hold reference
                    donors. The estimate of `neff estimate`
                    with A in the place of the affected group: differences inside each such source, weights (1/a_s + 1/r_s)⁻¹.
                    The source cancels; differences between donors do not.
    across sources  no source holds A and its reference: the difference cannot be told from the source, and nothing is estimated.
  Genes: a gene is tested for a cluster when CPM > 1 in at least 30% of the samples of the cluster or of its reference. The filter is
       set per comparison, so that a gene confined to a rare cell type is kept for that cell type.
  Comparison without pairing: all donors with A against all donors with the reference, donors and sources ignored. It equals the
       within-donor estimate when every donor holds both, and departs from it as the reference is taken from other donors (another
       source, or donors holding other cell types). Reported as the fraction of its top 100 genes (largest absolute difference) that
       are also in the top 100 of the within-donor estimate, next to the fraction expected if the donors holding A were a random draw
       of the donors holding the reference (median and 2.5th percentile of 50 draws of as many reference donors). A low fraction shows
       that the ranking depends on which donors supply the reference; it does not show that the unpaired markers have the wrong sign.
       Reversed genes (opposite sign, both differences above 0.5 log2) are counted separately; they are expected where the donors
       holding the cluster come from a source without the reference.
"""
import json, sys, warnings
import numpy as np, pandas as pd
from scipy import stats

from . import NAME, VERSION
from .data import load_pair, meta_frame, add_table_args, resolve_cell_type, DETECT, CPM_MIN
from .estimate import bh, within_source_fit, DEFAULT_EXCL_CT, _clean, _fmt

TOP_K = 100
REV_MIN = 0.5             # log2 difference both estimates must exceed for a gene to count as reversed between them
N_DRAW = 50               # random draws of reference donors for the expected top-100 agreement
MIN_PAIRS = 3             # paired donors below which the estimate is marked as resting on few donors; also the donors a source needs for its sign to be read
D_DONOR, D_SOURCE, D_ACROSS = 'within donors', 'within sources', 'across sources'


def unit_means(L, m):
    """Collapse the rows of one tissue to (donor, source, cell type) means. Returns (Y, table with columns unit, donor, src, ct[, cells])."""
    keys = m.donor.astype(str) + '\x1f' + m.src.astype(str) + '\x1f' + m.ct.astype(str)
    codes, uniq = pd.factorize(keys.values)
    Y = np.zeros((len(uniq), L.shape[1])); np.add.at(Y, codes, L[m.index.values]); Y /= np.bincount(codes)[:, None]
    parts = [u.split('\x1f') for u in uniq]
    U = pd.DataFrame(dict(donor=[p[0] for p in parts], src=[p[1] for p in parts], ct=[p[2] for p in parts]))
    U['unit'] = U.donor + '\x1f' + U.src
    if 'cells' in m.columns: U['cells'] = np.bincount(codes, weights=m.cells.values.astype(float), minlength=len(uniq))
    return Y, U


def profiles(Y, U, cluster, reference=None):
    """Per donor (unit): the cluster's profile and the reference profile. reference None = the unweighted mean of the other cell types of the donor.
    Returns (table of units with columns unit, donor, src, hasA, hasR, n_ref, YA, YR) with NaN rows where a profile is missing."""
    units, ucode = np.unique(U.unit.values, return_inverse=True); n, G = len(units), Y.shape[1]
    isA = (U.ct.values == cluster); isR = (~isA) if reference is None else U.ct.isin(list(reference)).values & ~isA
    YA = np.full((n, G), np.nan); YA[ucode[isA]] = Y[isA]
    S = np.zeros((n, G)); np.add.at(S, ucode[isR], Y[isR]); cnt = np.bincount(ucode[isR], minlength=n)
    YR = np.full((n, G), np.nan); has = cnt > 0; YR[has] = S[has] / cnt[has][:, None]
    first = pd.Series(np.arange(len(U)), index=ucode).groupby(level=0).first().values
    T = pd.DataFrame(dict(unit=units, donor=U.donor.values[first], src=U.src.values[first],
                          hasA=np.bincount(ucode[isA], minlength=n) > 0, hasR=has, n_ref=cnt))
    if 'cells' in U.columns: T['cells'] = np.bincount(ucode[isA], weights=U.cells.values[isA], minlength=n)
    return T, YA, YR


def marker_fit(T, YA, YR, min_pairs=MIN_PAIRS, seed=0):
    """The estimate of one cluster against its reference. Returns a dict with design ('within donors', 'within sources' or 'across sources'),
    the design counts and, unless across sources, per-gene arrays beta, se, t, p, q, het_p, pooled_beta and per-source differences."""
    hasA, hasR, src = T.hasA.values, T.hasR.values, T.src.values.astype(str)
    pair = hasA & hasR; n = int(pair.sum()); G = YA.shape[1]
    srcA = pd.Series(src[hasA]).value_counts()
    out = dict(n_cluster=int(hasA.sum()), n_reference=int(hasR.sum()), n_pairs=n, n_sources_cluster=int(len(srcA)),
               n_sources_pairs=int(len(set(src[pair]))), paired_share=n / max(int(hasA.sum()), 1),
               top_source=str(srcA.index[0]) if len(srcA) else '', top_source_share=float(srcA.iloc[0] / srcA.sum()) if len(srcA) else np.nan)
    if 'cells' in T.columns and T.cells.sum() > 0:
        c = T.groupby('src').cells.sum(); out.update(top_source_cells=str(c.idxmax()), top_source_share_cells=float(c.max() / c.sum()),
                                                      paired_share_cells=float(T.cells.values[pair].sum() / T.cells.sum()))
    with np.errstate(all='ignore'):
        pooled_beta = np.nanmean(YA[hasA], 0) - np.nanmean(YR[hasR], 0) if hasA.any() and hasR.any() else np.full(G, np.nan)
    out['pooled_beta'] = pooled_beta
    extra = int((hasA & ~hasR & np.isin(src, src[hasR])).sum())      # donors with the cluster only, in sources that hold reference donors
    if n >= min_pairs or (n >= 1 and extra == 0):
        D = YA[pair] - YR[pair]; s = src[pair]; beta = D.mean(0); df = n - 1
        with np.errstate(all='ignore'), warnings.catch_warnings():
            warnings.simplefilter('ignore')
            if df >= 1: se = np.sqrt(D.var(0, ddof=1) / n); t = beta / se; p = 2 * stats.t.sf(np.abs(t), df)
            else: se = np.full(G, np.nan); t = se.copy(); p = se.copy()
            by = {k: D[s == k].mean(0) for k in sorted(set(s))}; ns = {k: int((s == k).sum()) for k in by}; K = len(by)
            if K >= 2 and n - K >= 1:
                ssb = sum(ns[k] * (by[k] - beta) ** 2 for k in by); ssw = sum(((D[s == k] - by[k]) ** 2).sum(0) for k in by)
                het_p = stats.f.sf((ssb / (K - 1)) / (ssw / (n - K)), K - 1, n - K)
            else:
                het_p = np.full(G, np.nan)
        big = [k for k in by if ns[k] >= min_pairs]                  # sources with enough donors to read their own sign
        same = sum((np.sign(by[k]) == np.sign(beta)).astype(int) for k in big) if big else np.zeros(G, int)
        out['n_sources_checked'] = len(big)
        # expected agreement of the unpaired comparison if the paired donors were a random draw of the reference donors
        iR = np.where(hasR)[0]; null = None
        if len(iR) > n and np.isfinite(beta).all():
            rng = np.random.default_rng(seed); mR = YR[iR].mean(0); tw = set(np.argsort(-np.abs(beta))[:TOP_K]); null = []
            for _ in range(N_DRAW):
                shift = YR[rng.choice(iR, n, replace=False)].mean(0) - mR
                null.append(len(tw & set(np.argsort(-np.abs(beta + shift))[:TOP_K])) / TOP_K)
        out['kept_null'] = null
        out.update(design=D_DONOR, beta=beta, se=se, t=t, p=p, q=bh(p), het_p=het_p, df=df, by_source=by, n_by_source=ns, same_sign_sources=same,
                   used=pair)
        return out
    if extra > 0:
        iA = np.where(hasA)[0]; iR = np.where(hasR)[0]
        L2 = np.vstack([YA[iA], YR[iR]])
        m2 = pd.DataFrame(dict(donor=[f'u{i}' for i in iA] + [f'u{i}' for i in iR], src=list(src[iA]) + list(src[iR]),
                               disease=['cluster'] * len(iA) + ['reference'] * len(iR)))
        f = within_source_fit(L2, m2, 'cluster', 'reference')
        used = (hasA | hasR) & np.isin(src, [u[0] for u in f['sources']])
        out.update(design=D_SOURCE, beta=f['beta'], se=f['se'], t=f['t'], p=f['p'], q=f['q'], het_p=f['het_p'], df=f['df'], by_source=f['by_source'],
                   n_by_source={u[0]: (u[1], u[2]) for u in f['sources']}, n_eff=4 * f['sum_w'],
                   same_sign_sources=sum((np.sign(d) == np.sign(f['beta'])).astype(int) for d in f['by_source'].values()),
                   n_sources_checked=len(f['by_source']), used=used)
        return out
    out.update(design=D_ACROSS, used=np.zeros(len(T), bool))
    return out


def summarize(fit, alpha):
    r = {k: fit[k] for k in ('design', 'n_cluster', 'n_reference', 'n_pairs', 'n_sources_cluster', 'n_sources_pairs', 'paired_share', 'top_source',
                             'top_source_share') if k in fit}
    for k in ('top_source_cells', 'top_source_share_cells', 'paired_share_cells', 'n_eff'):
        if k in fit: r[k] = fit[k]
    if fit['design'] == D_ACROSS:
        r.update(estimate=False); return r
    K = len(fit['by_source']); Kc = fit['n_sources_checked']
    r.update(estimate=True, df=fit['df'], n_sources_used=K, n_sources_checked=Kc, calls=int(np.nansum(fit['q'] < alpha)),
             het_genes=int(np.nansum(bh(fit['het_p']) < alpha)) if np.isfinite(fit['het_p']).any() else None)
    ok = np.isfinite(fit['beta']) & np.isfinite(fit['pooled_beta'])
    if ok.sum() >= TOP_K:
        idx = np.where(ok)[0]; tw = idx[np.argsort(-np.abs(fit['beta'][idx]))[:TOP_K]]; tp = idx[np.argsort(-np.abs(fit['pooled_beta'][idx]))[:TOP_K]]
        r['unpaired_top_kept'] = len(set(tw) & set(tp)) / TOP_K
        b, u = fit['beta'][idx], fit['pooled_beta'][idx]
        r['unpaired_reversed'] = int(((np.sign(b) != np.sign(u)) & (np.minimum(np.abs(b), np.abs(u)) >= REV_MIN)).sum())
        r['top_all_sources'] = float(np.mean(fit['same_sign_sources'][tw] == Kc)) if Kc >= 2 else None
    else:
        r['unpaired_top_kept'] = None; r['top_all_sources'] = None; r['unpaired_reversed'] = None
    nul = fit.get('kept_null')
    r['unpaired_top_kept_expected'] = float(np.median(nul)) if nul else None
    r['unpaired_top_kept_expected_lo'] = float(np.percentile(nul, 2.5)) if nul else None
    r['unpaired_differs'] = bool(r['unpaired_top_kept'] < r['unpaired_top_kept_expected_lo']) if (nul and r['unpaired_top_kept'] is not None) else None
    return r


def run(meta, L, genes, clusters=None, reference=None, exclude_ct=(), alpha=0.05, min_pairs=MIN_PAIRS, want_genes=False, want_design=False,
        by_source=False, det=None):
    """meta: columns donor/src/ct/tissue[/cells], rows aligned with L (index 0..n-1). det: optional boolean samples × genes matrix (CPM > 1);
    with it, each cluster is tested on the genes detected in ≥30% of its samples or of its reference's samples.
    Returns (cluster rows, per-gene tables, design tables)."""
    excl = set(DEFAULT_EXCL_CT) | set(exclude_ct or []); rows, generows, designrows = [], [], []
    for ti, m in meta.groupby('tissue'):
        m = m[~m.ct.astype(str).isin(excl)]
        if m.ct.nunique() < 2: continue
        Y, U = unit_means(L, m)
        for ct in sorted(m.ct.unique()):
            if clusters is not None and ct not in clusters: continue
            if reference is not None and not (set(reference) - {ct}) & set(m.ct.unique()): continue
            if det is not None:
                ia = m.index[(m.ct == ct).values].values
                ir = m.index[((m.ct != ct) if reference is None else (m.ct.isin(list(reference)) & (m.ct != ct))).values].values
                keep = (det[ia].mean(0) >= DETECT) | (det[ir].mean(0) >= DETECT if len(ir) else False)
            else:
                keep = np.ones(L.shape[1], bool)
            g_ct = np.asarray(genes)[keep]
            T, YA, YR = profiles(Y[:, keep], U, ct, reference); fit = marker_fit(T, YA, YR, min_pairs)
            r = dict(tissue=ti, cell_type=ct, reference='rest' if reference is None else '; '.join(sorted(set(reference) - {ct})), genes_tested=int(keep.sum()),
                     **summarize(fit, alpha))
            if fit['design'] == D_DONOR:
                r['sources'] = '; '.join(f'{k} ({v})' for k, v in fit['n_by_source'].items())
                r['reason'] = ('paired within donors' + ('' if fit['n_pairs'] >= min_pairs else f'; {fit["n_pairs"]} donor(s) only' + ('' if fit['df'] >= 1 else ', effect only'))
                               + ('' if r['n_sources_checked'] >= 2 else '; not checked in a second source'))
            elif fit['design'] == D_SOURCE:
                r['sources'] = '; '.join(f'{k} ({a} v {b})' for k, (a, b) in fit['n_by_source'].items())
                r['reason'] = (f'{fit["n_pairs"]} donor(s) hold both; compared within sources, donors not paired'
                               + ('' if fit['df'] >= 1 else '; no residual degrees of freedom, effect only'))
            else:
                r['sources'] = ''; r['reason'] = 'no source holds the cluster and its reference: the difference cannot be told from the source'
            rows.append(r)
            if want_genes and fit['design'] != D_ACROSS:
                Gt = dict(tissue=ti, cell_type=ct, gene=g_ct, design=fit['design'], beta=fit['beta'], se=fit['se'], t=fit['t'], p=fit['p'], q=fit['q'],
                          het_p=fit['het_p'], same_sign_sources=fit['same_sign_sources'], unpaired_beta=fit['pooled_beta'])
                if by_source: Gt.update({f'beta[{k}]': d for k, d in fit['by_source'].items()})
                generows.append(pd.DataFrame(Gt))
            if want_design:
                keep = (T.hasA | T.hasR).values
                designrows.append(pd.DataFrame(dict(tissue=ti, cell_type=ct, donor=T.donor[keep], source=T.src[keep], has_cluster=T.hasA[keep],
                                                    has_reference=T.hasR[keep], n_reference_cell_types=T.n_ref[keep], used=fit['used'][keep])))
    return rows, generows, designrows


def report(rows, a):
    if not rows:
        print('\nno cluster found (check the cell-type column, --cluster and --reference)'); return
    W = 164
    print('\n' + '=' * W)
    print(f'{"design":15s} {"cell type":34s} {"donors":>6s} {"both":>5s} {"paired":>6s} {"src":>4s} {"top src":>7s} {"calls":>6s} {"het":>6s} | '
          f'{"unpaired: top100 kept":>21s} {"expected":>9s} {"reversed":>8s} {"all sources agree":>17s}  sources (donors holding both)')
    print('=' * W)
    for r in rows:
        ct = (f'{r["tissue"]}/' if r['tissue'] else '') + str(r['cell_type'])
        head = (f'{r["design"]:15s} {ct[:34]:34s} {r["n_cluster"]:6d} {r["n_pairs"]:5d} {r["paired_share"]:6.0%} {r["n_sources_pairs"]:4d} '
                f'{r["top_source_share"]:7.0%}')
        if not r['estimate']:
            print(f'{head} {"-":>6s} {"-":>6s} | {"-":>21s} {"-":>9s} {"-":>8s} {"-":>17s}  {r["reason"]}'); continue
        kept = _fmt(r["unpaired_top_kept"], "{:.0%}") + ('*' if r.get('unpaired_differs') else '')
        print(f'{head} {r["calls"]:6d} {_fmt(r["het_genes"], "{:d}"):>6s} | {kept:>21s} {_fmt(r["unpaired_top_kept_expected"], "{:.0%}"):>9s} '
              f'{_fmt(r["unpaired_reversed"], "{:d}"):>8s} {_fmt(r["top_all_sources"], "{:.0%}"):>17s}  {r["sources"][:44]}')
    R = pd.DataFrame(rows); n = {d: int((R.design == d).sum()) for d in (D_DONOR, D_SOURCE, D_ACROSS)}
    print('=' * W)
    nd = int(R.get('unpaired_differs', pd.Series(dtype=object)).fillna(False).astype(bool).sum())
    print(f'{len(R)} cluster(s): {n[D_DONOR]} compared within donors, {n[D_SOURCE]} within sources, {n[D_ACROSS]} across sources only (not estimated). '
          f'{nd} cluster(s) marked *: the unpaired comparison ranks the top {TOP_K} genes differently than expected.')
    print(f"""How to read this.
  A comparison between cell types is formed inside a donor: what a source adds to both cell types cancels, and only the part that differs
  between them (source x cell type) remains. "donors" = donors holding the cluster; "both" = donors holding the cluster and its reference
  ({'the rest: the unweighted mean of the other cell types of the donor' if a.reference is None else 'the cell types of --reference'}); "paired" = both / donors; "src" = sources of the paired donors;
  "top src" = share of the cluster's donors that come from its largest source.
  within donors: paired t-test on the donors holding both; "calls" = genes at q < {a.alpha}; "het" = genes whose difference
  varies between sources at q < {a.alpha} (source x cell type); "all sources agree" = fraction of the top {TOP_K} genes (largest absolute
  difference) with the same sign in every source holding >= {a.min_pairs} such donors (given for two or more such sources).
  "unpaired: top100 kept" = fraction of the top {TOP_K} genes of the comparison that ignores donors and sources (all donors with the cluster
  against all donors with the reference) that are also in the top {TOP_K} within donors. It is 100% when every donor holds both and falls as
  the reference is taken from other donors. "expected" = the same fraction if the donors holding the cluster were a random draw of the
  donors holding the reference (median of {N_DRAW} draws); * = below the 2.5th percentile of the draws: the donors holding the cluster differ
  from the other reference donors (their source, or the cell types they hold), and the ranking of markers from a pooled test depends on
  that difference. A low value means that the ranking changed, not that the unpaired markers have the wrong sign. "reversed" = genes
  with opposite sign in the two comparisons and both differences above {REV_MIN} log2; they are expected where the donors holding the
  cluster come from a source without the reference.
  Genes are tested per cluster: CPM > 1 in at least {DETECT:.0%} of the samples of the cluster or of its reference.
  within sources: fewer than {a.min_pairs} donors hold both and other donors with the cluster sit in sources with reference donors; compared
  inside each such source (as in {NAME} estimate). across sources: the cluster and its reference never share a source; no estimate.""")


def cmd_markers(a):
    C, T = load_pair(a.counts, a.table, a)
    meta = meta_frame(T, a, need=('donor', 'source'))
    if resolve_cell_type(a, T.columns) is None: sys.exit(f'column "cell_type" missing from the sample table: {NAME} markers compares cell types (--cell-type)')
    if a.cells:
        if a.cells not in T.columns: sys.exit(f'column "{a.cells}" missing from the sample table; it has {list(T.columns)}')
        meta['cells'] = pd.to_numeric(T.loc[meta.index, a.cells], errors='coerce').fillna(0).values
    if a.healthy_only:
        if a.disease not in T.columns: sys.exit(f'--healthy-only needs the disease column "{a.disease}"')
        meta = meta[meta.disease == a.normal]
        if not len(meta): sys.exit(f'no sample carries the healthy label "{a.normal}"')
    S = np.asarray(C.loc[meta.index].values, dtype=np.float64); meta = meta.reset_index(drop=True); det = None
    if a.normalized: L = S; genes = C.columns.values
    else:
        # CPM on the library of all genes; a gene is kept if CPM > 1 in >= 30% of the samples of at least one (tissue, cell type) group,
        # and then tested per cluster on the samples of the cluster and of its reference (see run)
        CPM = S / np.maximum(S.sum(1, keepdims=True), 1) * 1e6; D = CPM > CPM_MIN; any_ct = np.zeros(S.shape[1], bool)
        for _, ix in meta.groupby(['tissue', 'ct']).indices.items(): any_ct |= D[ix].mean(0) >= DETECT
        L = np.log2(CPM[:, any_ct] + 1); det = D[:, any_ct]; genes = C.columns.values[any_ct]; del CPM, D
    print(f'\n{NAME} markers | samples {len(meta):,} | donors {meta.donor.nunique():,} | genes detected in at least one cell type {len(genes):,} | sources {meta.src.nunique()} | '
          f'cell types {meta.ct.nunique()} | reference {"rest" if a.reference is None else ", ".join(a.reference)}'
          + (f' | donors with label "{a.normal}" only' if a.healthy_only else ''))
    rows, generows, designrows = run(meta, L, genes, set(a.cluster) if a.cluster else None, a.reference, a.exclude_cell_types, a.alpha, a.min_pairs,
                                     bool(a.genes_out), bool(a.design_out), a.by_source, det)
    report(rows, a)
    if a.json:
        json.dump(dict(tool=NAME, version=VERSION, model='paired difference cluster - reference within donors on log2(CPM+1)', alpha=a.alpha, top_k=TOP_K,
                       min_pairs=a.min_pairs, reference='rest' if a.reference is None else list(a.reference),
                       clusters=[{k: _clean(v) for k, v in r.items()} for r in rows]), open(a.json, 'w'), indent=1)
        print(f'machine-readable output written to {a.json}')
    if a.genes_out:
        Gt = pd.concat(generows, ignore_index=True) if generows else pd.DataFrame(columns=['tissue', 'cell_type', 'gene', 'design', 'beta', 'se', 't', 'p', 'q'])
        Gt.to_csv(a.genes_out, sep='\t', index=False); print(f'per-gene estimates ({len(Gt):,} rows) written to {a.genes_out}')
    if a.design_out:
        Dt = pd.concat(designrows, ignore_index=True) if designrows else pd.DataFrame(columns=['tissue', 'cell_type', 'donor', 'source', 'has_cluster', 'has_reference', 'used'])
        Dt.to_csv(a.design_out, sep='\t', index=False); print(f'design ({len(Dt):,} donor rows) written to {a.design_out}')
    return rows


def add_parser(sub):
    c = sub.add_parser('markers', help='comparisons between cell types (clusters) within donors: how many donors and sources hold a cluster with its reference, and the paired estimate')
    c.add_argument('counts', help='pseudobulk raw counts per donor and cell type: genes x samples (or samples x genes) CSV/TSV/parquet, or .h5ad with obs')
    c.add_argument('table', nargs='?', help='sample table (CSV/TSV) with donor, source, cell_type; optional for .h5ad')
    c.add_argument('--cluster', nargs='*', default=None, help='cell type(s) to test; default every cell type')
    c.add_argument('--reference', nargs='*', default=None, help="reference cell type(s); default the rest (the donor's other cell types)")
    c.add_argument('--healthy-only', action='store_true', help='use only the donors carrying the healthy label (--normal)')
    c.add_argument('--normal', default='normal', help='healthy label for --healthy-only (default "normal")')
    c.add_argument('--cells', default=None, help='optional column with the number of cells of each sample; adds the shares counted in cells')
    c.add_argument('--min-pairs', type=int, default=MIN_PAIRS, help=f'donors holding both below which a cluster is marked as resting on few donors, and donors a source needs for its sign to be read (default {MIN_PAIRS})')
    add_table_args(c)
    c.add_argument('--normalized', action='store_true', help='matrix is already log2(CPM+1)-like; skip CPM, detection filter and log2')
    c.add_argument('--exclude-cell-types', nargs='*', default=None, help='cell-type labels to skip (always skipped: unknown, NA, nan)')
    c.add_argument('--alpha', type=float, default=0.05, help='q-value threshold for the calls counted in the report (default 0.05)')
    c.add_argument('--by-source', action='store_true', help="add each source's own difference to --genes-out (columns beta[source])")
    c.add_argument('--genes-out', default=None, help='TSV of per-gene estimates: beta, se, t, p, q, het_p, sources with the same sign, and the unpaired difference')
    c.add_argument('--design-out', default=None, help='TSV of the donors of each cluster: source, whether they hold the cluster and the reference, whether used')
    c.add_argument('--json', default=None)
