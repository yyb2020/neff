"""check subcommand: reads only the donor table (obs of an h5ad, local or via remote HTTP range requests; or a CSV/TSV table), never the expression matrix.
At the donor level it reports Cramér V between disease and each candidate batch column, and builds the disease–source design graph from the most
collinear column (or the column the user names): three tiers, or not graded (Box 1: adequate / limited / confounded; not graded when no source is recorded;
set by the direct-edge n_eff), n_eff = 4/R_eff, direct-edge n_eff, degree, leave-one-donor-out connectivity, and a warning for donors spanning sources.
Between-source consistency ρ needs expression data and is computed by calibrate."""
import json, re, sys
import numpy as np, pandas as pd

from . import NAME, VERSION
from .data import is_blank
from .graph import (design_graph, crossed_sources, tier_of, single_source_neff, connection_of, refines_disease, multi_source_donors,
                    NEFF_INFER, MIN_DONORS, RHO_REJECT, T_INF, T_DESC, T_CAL, T_UNREAD, TIERS, CONS_OFF, CONS_NA, donor_tab)

BATCHY = re.compile(r'stud(y|ies)|dataset|batch|librar|pool|chip|lot|cent(er|re)|institut|cohort|'
                    r'\brun\b|experiment|source|process|bead|gem|chemistr|platform|sequenc|flow.?cell|'
                    r'\bwell\b|channel|lane|plate|assay|suspension|sample_?id|sample_?uuid|'
                    r'specimen|collection|protocol|reference|alignment|version|'
                    r'fresh|frozen|cryo|fixat|dissociat|enzym|digest|kit|'
                    r'10x|illumina|nova|hiseq|facility|operator|date|rack|slot', re.I)
# Derived biological/clinical columns must not be treated as batch (otherwise a real biological variable is taken as a confounder and the verdict is misleading)
SKIP = re.compile(r'ontology_term_id|observation_joinid|is_primary|'
                  r'condition|status|lesion|treat|stage|grade|sever|outcome|respons|'
                  r'phenotyp|diagnos|therap|drug|medicat|smok|bmi|age|sex|ethnic|'
                  r'development|disease|cell_?type|tissue|donor|subject|patient', re.I)
BIO_WARN = re.compile(r'site|region|segment|zone|layer|depth|anatom', re.I)
TABLE_EXT = ('.csv', '.tsv', '.txt', '.csv.gz', '.tsv.gz', '.txt.gz')


def open_obs(path):
    import h5py
    if path.startswith('http'):
        from .rangefile import RangeFile
        return h5py.File(RangeFile(path), 'r')
    return h5py.File(path, 'r')


def read_col(o, k, n):
    import h5py
    try:
        g = o[k]
        if isinstance(g, h5py.Group) and 'categories' in g:
            c = g['categories'][:]
            c = np.array([x.decode(errors='replace') if isinstance(x, bytes) else str(x) for x in c], dtype=object)
            if len(c) > 5000: return None
            cd = g['codes'][:]
            return pd.Series(np.where(cd >= 0, c[np.clip(cd, 0, None)], 'NA').astype(str))
        if isinstance(g, h5py.Dataset) and g.shape == (n,):
            v = g[:]
            if v.dtype.kind in 'SU':
                return pd.Series(np.array([x.decode(errors='replace') if isinstance(x, bytes) else str(x) for x in v]))
            if v.dtype.kind in 'biu' and len(np.unique(v)) <= 5000:
                return pd.Series(v.astype(str))
    except Exception:
        pass
    return None


def cramer_v(a, b):
    from scipy import stats
    t = pd.crosstab(a, b)
    if min(t.shape) < 2: return float('nan')
    try: chi2 = stats.chi2_contingency(t)[0]
    except Exception: return float('nan')
    return float(np.sqrt(chi2 / (t.values.sum() * (min(t.shape) - 1))))


def read_table(path):
    sep = '\t' if path.lower().endswith(('.tsv', '.tsv.gz', '.txt', '.txt.gz')) else ','
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)


def _auto_cols(keys, a, idx=None):
    return [k for k in keys if k not in (idx, a.disease, a.donor) and BATCHY.search(k) and not SKIP.search(k)]


def _missing(s):
    """Blank or NA-like labels (see data.is_blank)."""
    return is_blank(s)


def _jsonable(x):
    """NaN and infinities become null, so that the JSON output stays valid."""
    if isinstance(x, dict): return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [_jsonable(v) for v in x]
    if isinstance(x, (float, np.floating)): return float(x) if np.isfinite(x) else None
    if isinstance(x, np.integer): return int(x)
    if isinstance(x, np.bool_): return bool(x)
    return x


def load_donor_frame(a):
    """Return (df: disease/donor/batch columns, cell count or None, candidate columns)."""
    if a.path.lower().endswith(TABLE_EXT):
        T = read_table(a.path)
        for k in (a.disease, a.donor):
            if k not in T.columns: sys.exit(f'column "{k}" not found; table has: {list(T.columns)[:40]}')
        cols = a.batch if a.batch else _auto_cols(T.columns, a)
        df = T[[a.disease, a.donor] + [k for k in cols if k in T.columns]].rename(columns={a.disease: 'disease', a.donor: 'donor'})
        return df, None, cols
    with open_obs(a.path) as h:
        o = h['obs']; idx = o.attrs.get('_index', 'index')
        n = o[idx].shape[0]
        dis = read_col(o, a.disease, n); don = read_col(o, a.donor, n)
        if dis is None or don is None:
            sys.exit(f'column "{a.disease}" or "{a.donor}" not found; obs has: {sorted(o.keys())[:40]}')
        cols = a.batch if a.batch else _auto_cols(o.keys(), a, idx)
        data = {'disease': dis, 'donor': don}
        for k in cols:
            v = read_col(o, k, n)
            if v is not None: data[k] = v
    return pd.DataFrame(data), n, cols


def unit_neff(a, col):
    """Direct-edge n_eff of every (tissue, cell type, disease), from donors with at least --min-cells rows (cells) there: the count of the paper's Box 1."""
    need = {'disease': a.disease, 'donor': a.donor, 'src': col, 'ct': a.cell_type, **({'tissue': a.tissue} if a.tissue else {})}
    if a.path.lower().endswith(TABLE_EXT):
        T = read_table(a.path); miss = [v for v in need.values() if v not in T.columns]
        if miss: sys.exit(f'column(s) {miss} not found')
        D = pd.DataFrame({k: T[v].values for k, v in need.items()}); mc = a.min_cells or 1
    else:
        with open_obs(a.path) as h:
            o = h['obs']; n = o[o.attrs.get('_index', 'index')].shape[0]; D = {k: read_col(o, v, n) for k, v in need.items()}
        miss = [need[k] for k, v in D.items() if v is None]
        if miss: sys.exit(f'column(s) {miss} not found')
        D = pd.DataFrame(D); mc = a.min_cells or 50
    if 'tissue' not in D: D['tissue'] = ''
    D = D[~_missing(D.src) & ~_missing(D.disease)]   # rows without a source or disease label are left out
    C = D.astype(str).groupby(['tissue', 'ct', 'disease', 'donor', 'src']).size().reset_index(name='cells'); C = C[C.cells >= mc]
    both = set(C[C.disease == a.normal].donor) & set(C[C.disease != a.normal].donor); C = C[~((C.disease == a.normal) & C.donor.isin(both))]
    rows = []
    for (ti, ct), m in C.groupby(['tissue', 'ct']):
        tab = donor_tab(m); G = design_graph(tab, a.normal, loo=False); nh = int(m[m.disease == a.normal].donor.nunique())
        for d, g in G.items():
            na = int(m[m.disease == d].donor.nunique())
            rows.append(dict(tissue=ti, cell_type=ct, disease=d, affected=na, healthy=nh, neff_direct=g['neff_direct'], neff_single=single_source_neff(tab, d, a.normal), design_tier=tier_of(g, a.batch_is_clinical),
                             enough_donors=bool(na >= a.min_donors and nh >= a.min_donors)))
    return rows


def print_units(units):
    print('\nPer tissue and cell type (design tier; units with enough affected and healthy donors)')
    U = pd.DataFrame(units); U = U[U.enough_donors]
    for d, q in U.groupby('disease'):
        c = q.design_tier.value_counts()
        print(f'  {d[:40]:40s} units {len(q):3d} | ' + ' | '.join(f'{t} {int(c.get(t, 0))}' for t in (T_INF, T_DESC, T_CAL)) +
              f' | direct n_eff median {q.neff_direct.median():.1f}, highest {q.neff_direct.max():.1f}')


def cmd_check(a):
    if a.tissue and not a.cell_type: sys.exit('--tissue requires --cell-type')
    df, n, cols = load_donor_frame(a)
    nod = _missing(df.disease); no_dis = dict(n=int(df.donor[nod].nunique()), rows=int(nod.sum()))
    if no_dis['rows']:   # a blank label is not a disease: left out and counted
        print(f'\n! {no_dis["n"]} donor(s) ({no_dis["rows"]} row(s)) have no label in "{a.disease}" and are left out; record their disease to include them.')
        df = df[~nod].reset_index(drop=True)
        if not len(df): sys.exit(f'no valid disease labels in column "{a.disease}": every row is blank or NA-like')
    if _missing(df.donor).any():
        sys.exit(f'blank or NA-like donor ID in column "{a.donor}" ({int(_missing(df.donor).sum())} row(s)); give every row its donor')
    bio = [k for k in cols if BIO_WARN.search(k)]
    if bio and not a.batch:
        print(f'\n! These auto-detected columns look anatomical and may be biology, not technical batch; '
              f'confirm or name the source with --batch: {bio}')
    # At the donor level (not the cell level): one row per (donor, disease); each batch column takes the donor's most frequent level
    extra = [k for k in df.columns if k not in ('disease', 'donor')]
    for k in extra: df[k] = df[k].where(~_missing(df[k]))   # a blank label is not a source level
    dd = (df.groupby(['donor', 'disease']).agg({k: (lambda s: s.value_counts().index[0] if s.notna().any() else np.nan) for k in extra}).reset_index()
          if extra else df[['donor', 'disease']].drop_duplicates())
    nz = sorted([d for d in dd.disease.unique() if d != a.normal])
    nb = dd[dd.disease == a.normal]
    print(f'\n{"cells " + format(n, ",") + " | " if n else ""}donors {dd.donor.nunique():,} | diseases {len(nz)} | '
          f'healthy donors {nb.donor.nunique()}')
    if not len(nb):
        print(f'\n! No "{a.normal}" level in the disease column: no healthy donors, every disease contrast has n_eff = 0.')
    if not nz:
        sys.exit(f'only healthy donors ("{a.normal}") in column "{a.disease}": no disease contrast to check (see --disease and --normal)')
    # a named source may hold a single level (a single-study design); auto-detected columns need two
    usable = {k: dd[k] for k in extra if (1 if a.batch else 2) <= dd[k].nunique() <= max(2, len(dd) // 2)}
    if not usable:
        print('\nNo usable source column (levels must lie between 2 and donors/2, or 1 for a column named with --batch; a column with one level per donor '
              'is donor identity and cannot serve as a source).')
        return
    rows = []
    for k, v in usable.items():
        V = cramer_v(dd.disease, v)
        for d in nz:
            s = dd[dd.disease == d]
            rows.append(dict(batch_col=k, nlev=int(v.nunique()), cramer_v=V, disease=d,
                             single_batch_frac=(lambda vc: float(vc.iloc[0]) if len(vc) else np.nan)(s[k].value_counts(normalize=True))))
    R = pd.DataFrame(rows)
    per = R.groupby(['batch_col', 'nlev']).agg(cramer_v=('cramer_v', 'first'),
                                              median_single_source_frac=('single_batch_frac', 'median')).reset_index()
    per = per.sort_values('cramer_v', ascending=False)
    pd.set_option('display.width', 200)
    print('\n' + '=' * 100)
    print('Collinearity of disease with each candidate source column (donor-level Cramér V; 1 = fully collinear)')
    print('=' * 100)
    print(per.to_string(index=False, float_format=lambda x: f'{x:.3f}'))

    col = a.batch[0] if (a.batch and len(a.batch) == 1 and a.batch[0] in usable) else per.iloc[0].batch_col
    n_all = int(dd.donor.nunique()); nos = dd[col].isna(); no_src = dict(n=int(dd[nos].donor.nunique()),
        healthy=int(dd[nos & (dd.disease == a.normal)].donor.nunique()), affected=int(dd[nos & (dd.disease != a.normal)].donor.nunique()))
    if no_src['n']:
        print(f'\n! {no_src["n"]} donor(s) have no label in "{col}" ({no_src["healthy"]} healthy, {no_src["affected"]} affected) and are left out '
              f'of the design graph; record their source to include them.')
        dd = dd[~nos]; df = df[df[col].notna()]
    ctab = pd.crosstab(dd[col], dd.disease)
    tab = {str(b): {str(d): int(ctab.loc[b, d]) for d in ctab.columns if ctab.loc[b, d] > 0} for b in ctab.index}
    G = design_graph(tab, a.normal)
    V = float(per.set_index('batch_col').loc[col].cramer_v)
    unreadable = bool(a.batch_is_clinical); refines = refines_disease(dd, col, 'disease', a.normal)
    multi = multi_source_donors(df, col, 'donor', 'disease')
    print('\n' + '=' * 100)
    print(f'Per disease; source = "{col}" ({"named" if a.batch else "the most collinear column"}); n_eff = 4/R_eff; '
          f'direct = sources holding both sides')
    print('=' * 100)
    out = []
    for d in nz:
        g = G.get(d, dict(connected=False, neff_graph=0.0, neff_direct=0.0, degree=0, loo_connected=None))
        direct = crossed_sources(tab, d, a.normal, 1); cr = crossed_sources(tab, d, a.normal, a.min_donors)
        s = dd[dd.disease == d]
        tier = tier_of(g, unreadable)
        note = ''
        single = single_source_neff(tab, d, a.normal)
        if tier == T_INF and single < NEFF_INFER:
            note = (f'no single source reaches {NEFF_INFER:.0f} (largest {single:.1f}): adequate only if the sources are shown to agree '
                    f'(`{NAME} calibrate`, rho > {RHO_REJECT}); otherwise limited')
        elif tier == T_INF and len(cr) >= 2:
            note = f'{len(cr)} sources hold {a.min_donors} a side: run calibrate for their consistency (rho <= {RHO_REJECT} -> limited)'
        out.append(dict(disease=d, n_donor=int(s.donor.nunique()), tier=tier, design_tier=tier, consistency=CONS_OFF if tier in (T_INF, T_DESC) else CONS_NA, design=connection_of(g), neff=g['neff_graph'],
                        neff_direct=g['neff_direct'], neff_single=single, degree=g['degree'], n_direct_sources=len(direct),
                        n_crossed_sources=len(cr), loo_connected=g['loo_connected'], note=note))
    order = {t: i for i, t in enumerate(TIERS)}
    out.sort(key=lambda r: (order[r['tier']], -r['neff_direct'], -r['neff']))
    for r in out:
        loo = '' if r['loo_connected'] in (None, True) else '  [disconnects if one donor is removed]'
        print(f"  {r['tier']:17s} {r['disease'][:40]:40s} donors {r['n_donor']:4d} | direct n_eff {r['neff_direct']:6.1f} "
              f"in {r['n_direct_sources']:2d} source(s) | graph n_eff {r['neff']:6.1f} | {r['design']:13s} | degree {r['degree']:2d}"
              f"{'  ' + r['note'] if r['note'] else ''}{loo}")
    print('  These are design tiers of the whole donor table: an upper limit for every tissue and cell type, before the consistency test (estimate, calibrate).')
    units = unit_neff(a, col) if a.cell_type else []
    if units: print_units(units)
    nt = {t: sum(1 for r in out if r['tier'] == t) for t in TIERS}
    nfr = sum(1 for r in out if r['loo_connected'] is False)
    print('\n' + '=' * 100)
    print(f'Summary over {len(out)} diseases: ' + ' | '.join(f'{t} {nt[t]}' for t in TIERS))
    print('=' * 100)
    print('n_eff = 4/R_eff, R_eff the resistance between the disease and the healthy node with donor counts as conductances:\n'
          '  the number of donors in a balanced single-source study of the same precision (5 v 5 gives 10, 20 v 20 gives 40).\n'
          '  The direct n_eff counts only sources holding both affected and healthy donors; under the additive model the source\n'
          '  effect cancels inside each such source, so many small crossed batches form a block design.\n'
          '  Cells enter only through the per-donor variance, never as replication. Degree = number of sources holding the disease.')
    if nt[T_UNREAD]:
        print(f'? Not graded: "{col}" was declared a clinical grouping (--batch-is-clinical), so no source is recorded; take each donor\'s source from the original study and pass it with --batch.')
    elif refines:
        print(f'? Every level of "{col}" holds a single disease label: a fully nested design if its levels are processing units, '
              f'no source at all if they are clinical groups. If they are clinical groups, rerun with --batch-is-clinical.')
    if nt[T_INF]:
        print(f'+ {nt[T_INF]} disease(s) graded adequate: direct n_eff >= {NEFF_INFER:.0f}; aggregate cells to donors and fit the source as a covariate.')
    if nt[T_DESC]:
        print(f'+ {nt[T_DESC]} disease(s) graded limited: direct edges with n_eff below {NEFF_INFER:.0f}; the same fit, read as limited.')
    if nt[T_CAL]:
        print(f'! {nt[T_CAL]} disease(s) without a direct edge (connected through other diseases, or disconnected): read them against '
              f'the sham-contrast null with `{NAME} calibrate`.')
    if nfr:
        print(f'! {nfr} connected disease(s) lose their connection when a single donor is removed.')
    if multi:
        lst = '; '.join(f'{d} ({", ".join(v)})' for d, v in list(multi.items())[:20]) + (f'; and {len(multi) - 20} more' if len(multi) > 20 else '')
        print(f'! {len(multi)} donor(s) appear in more than one level of "{col}": {lst}. '
              f'The design graph assumes one source per donor; check that donor IDs are unique across studies, then assign each donor to one source or merge the sources it spans.')
    print(f'\nNext: `{NAME} calibrate <pseudobulk> <sample table>` grades every (disease, cell type) and tests between-source consistency.')
    if a.json:
        json.dump(_jsonable(dict(tool=NAME, version=VERSION, n_cells=int(n) if n else None, n_donor=n_all, n_donor_no_disease=no_dis['n'], n_donor_no_source=no_src['n'],
                       n_donor_no_source_healthy=no_src['healthy'], n_donor_no_source_affected=no_src['affected'],
                       neff_scale='4/R_eff', neff_adequate_threshold=NEFF_INFER, source_col=str(col), not_graded_no_source=bool(unreadable),
                       source_refines_disease=bool(refines),
                       multi_source_donors=multi, per_source_col=per.to_dict('records'), per_disease=out, per_unit=units)), open(a.json, 'w'), indent=1)
        print(f'machine-readable output written to {a.json}')
    return out


def add_parser(sub):
    c = sub.add_parser('check', help='donor-table design graph: tier by design, n_eff = 4/R_eff, leave-one-donor-out connectivity')
    c.add_argument('path', help='h5ad (local or https URL; only obs is read) or a CSV/TSV donor/cell table')
    c.add_argument('--disease', default='disease')
    c.add_argument('--donor', default='donor_id')
    c.add_argument('--normal', default='normal', help='healthy level of the disease column')
    c.add_argument('--batch', nargs='*', default=None, help='source column(s); auto-detected by name if omitted')
    c.add_argument('--min-donors', type=int, default=MIN_DONORS,
                   help='donors on each side for a source to enter the between-source consistency check (default 5)')
    c.add_argument('--cell-type', dest='cell_type', default=None, help='cell-type column: also give n_eff for every tissue and cell type, as graded in the paper')
    c.add_argument('--tissue', default=None, help='tissue column; requires --cell-type (--tissue alone is an error)')
    c.add_argument('--min-cells', type=int, default=None, help='cells a donor needs in a cell type (default 50 for h5ad, 1 for a table)')
    c.add_argument('--batch-is-clinical', action='store_true', help='the source column is a clinical grouping: no source recorded, not graded')
    c.add_argument('--json', default=None)
