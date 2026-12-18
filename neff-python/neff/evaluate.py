"""evaluate subcommand: scores the user's own correction output (the brain benchmark of the paper's Methods).

Precondition (the user's responsibility): the healthy donors of the disease source B were withheld during training/correction and only passed
through the fitted correction.
Two numbers are reported:
  (i)  how much laboratory effect was removed: the cosine between the sham contrast of the withheld healthy donors and the pooled-control
       estimate, the sham alignment S, before vs after correction;
  (ii) how much disease was recovered: if a within-study reference exists (B's affected donors vs B's withheld healthy donors, ≥5 donors on each
       side per class), the agreement A and the paired gain (fixed halvings, 95% interval from a two-level bootstrap). Without a reference only (i)
       is reported, stating explicitly that (ii) cannot be scored.

Paired evaluation uses the same splits for both estimates.
  Participating cell classes: in the reference table, ≥5 affected donors of B, ≥5 healthy donors of B and ≥5 healthy donors outside B (donors
    deduplicated), sorted by name, class index ci.
  Halving r (r = 0..19): rng = default_rng([20261027 + draw, ci, r]); affected donors and withheld healthy donors are each sorted and then permuted,
    the first half is 1, the second half 2.
  Reference (truth): truth = mean of affected₁ − mean of withheld healthy₁ in the reference pseudobulk; ceiling C = cos(truth, the same expression for half 2).
  Pooled-control estimate: nest = P[affected₂].mean − P[external healthy].mean; sham contrast: fake = P[withheld healthy₂].mean − P[external healthy].mean.
  A = cos(nest, truth), S = cos(fake, nest); a halving is skipped if it has < 2 affected₂ rows, < 5 external healthy rows or < 2 withheld healthy₂ rows.
  Per class, the median over r; overall, the median over classes. Paired difference = corrected − uncorrected (same (class, r));
  gain = median over classes(median over r(difference));
  two-level bootstrap: rng = default_rng(1), 2,000 draws: resample classes with replacement, then for each drawn class resample its r with
  replacement, take the median of medians; 2.5/97.5 percentiles.
  The two training seeds are reported separately.
"""
import json, sys
import numpy as np, pandas as pd

from . import NAME, VERSION
from .data import log_cpm, load_pair, meta_frame, add_table_args, read_matrix, read_sample_table, orient, check_ids, resolve_cell_type, is_blank
from .graph import MIN_DONORS

HALVING_SEED = 20261027
NSPLIT = 20
NBOOT = 2000


def cos(a, b):
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float(a @ b / (na * nb)) if na > 0 and nb > 0 else np.nan


def roles(pmeta, donor_info, B, D, normal):
    """Label each row of the corrected matrix with a role: affected (B's affected donors) / ext (healthy donors outside B) / hidden (B's withheld healthy donors) / ''."""
    dis = pmeta.donor.map(donor_info['disease']) if 'disease' not in pmeta else pmeta.disease
    src = pmeta.donor.map(donor_info['src']) if 'src' not in pmeta else pmeta.src
    dis = dis.fillna('').astype(str); src = src.fillna('').astype(str)
    r = np.full(len(pmeta), '', dtype=object)
    r[((dis == D) & (src == B)).values] = 'affected'
    r[((dis == normal) & (src != B) & (src != '')).values] = 'ext'
    r[((dis == normal) & (src == B)).values] = 'hidden'
    return r


def score(Lref, mref, B, D, modes, normal='normal', draw=0, nsplit=NSPLIT, min_donors=MIN_DONORS, restrict_affected=None):
    """Lref/mref: reference pseudobulk (log scale) and its sample table (donor, disease, src, ct; index aligned with the rows of Lref).
    modes: {name: (P, pmeta)}, P on log scale with the same gene order as Lref; pmeta has donor, ct, role.
    restrict_affected: if a donor set is given, only these affected donors are used in the reference (as in the paper's subsampling
    configuration). Returns one row per (mode, class, r)."""
    norm = mref[mref.disease == normal]
    cts = sorted({ct for ct, g in mref[(mref.src == B) & (mref.disease == D)].groupby('ct') if g.donor.nunique() >= min_donors
                  and norm[(norm.src == B) & (norm.ct == ct)].donor.nunique() >= min_donors
                  and norm[(norm.src != B) & (norm.ct == ct)].donor.nunique() >= min_donors})
    m_src = mref[mref.src == B]
    if restrict_affected is not None: m_src = m_src[(m_src.disease != D) | m_src.donor.isin(restrict_affected)]
    rows = []
    for mode, (P, pm) in modes.items():
        hidden = set(pm.donor[pm.role == 'hidden'])
        for ci, ct in enumerate(cts):
            Dm = m_src[(m_src.disease == D) & (m_src.ct == ct)]; Nbm = norm[(norm.src == B) & (norm.ct == ct) & norm.donor.isin(hidden)]
            if Dm.donor.nunique() < min_donors or Nbm.donor.nunique() < min_donors: continue
            for r in range(nsplit):
                _r = np.random.default_rng([HALVING_SEED + draw, ci, r])
                dd = _r.permutation(np.array(sorted(Dm.donor.unique()))); nn = _r.permutation(np.array(sorted(Nbm.donor.unique())))
                D1, D2 = set(dd[:len(dd) // 2]), set(dd[len(dd) // 2:]); N1, N2 = set(nn[:len(nn) // 2]), set(nn[len(nn) // 2:])
                truth = Lref[Dm.index.values[Dm.donor.isin(D1).values]].mean(0) - Lref[Nbm.index.values[Nbm.donor.isin(N1).values]].mean(0)
                truth2 = Lref[Dm.index.values[Dm.donor.isin(D2).values]].mean(0) - Lref[Nbm.index.values[Nbm.donor.isin(N2).values]].mean(0)
                i2 = np.where((pm.ct == ct).values & pm.donor.isin(D2).values & (pm.role == 'affected').values)[0]
                io_ = np.where((pm.ct == ct).values & (pm.role == 'ext').values)[0]
                ih = np.where((pm.ct == ct).values & pm.donor.isin(N2).values & (pm.role == 'hidden').values)[0]
                if len(i2) < 2 or len(io_) < min_donors or len(ih) < 2: continue
                nest = P[i2].mean(0) - P[io_].mean(0); fake = P[ih].mean(0) - P[io_].mean(0)
                rows.append(dict(mode=mode, cell_type=ct, r=r, A=cos(nest, truth), S=cos(fake, nest), ceil=cos(truth, truth2)))
    return pd.DataFrame(rows), cts


def score_sham_only(modes, min_donors=MIN_DONORS):
    """Without a within-study reference only (i) is computed: the cosine between the sham contrast (all withheld healthy donors vs external healthy) and the estimate (all affected donors vs external healthy)."""
    rows = []
    for mode, (P, pm) in modes.items():
        for ct in sorted(pm.ct.unique()):
            ia = np.where((pm.ct == ct).values & (pm.role == 'affected').values)[0]
            io_ = np.where((pm.ct == ct).values & (pm.role == 'ext').values)[0]
            ih = np.where((pm.ct == ct).values & (pm.role == 'hidden').values)[0]
            if len(ia) < 2 or len(io_) < min_donors or len(ih) < 1: continue
            nest = P[ia].mean(0) - P[io_].mean(0); fake = P[ih].mean(0) - P[io_].mean(0)
            rows.append(dict(mode=mode, cell_type=ct, S=cos(fake, nest), n_hidden=len(ih), n_affected=len(ia)))
    return pd.DataFrame(rows)


def two_level(diff, nboot=NBOOT):
    """diff: DataFrame class × r of paired differences."""
    cts_ = diff.index.values; rng = np.random.default_rng(1); out = []
    for _ in range(nboot):
        pick = rng.choice(cts_, len(cts_), replace=True)
        med = [np.median(rng.choice(diff.loc[c].dropna().values, diff.loc[c].notna().sum(), replace=True)) for c in pick]
        out.append(np.median(med))
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def summarize(R, baseline, nboot=NBOOT):
    """Per correction mode: levels of A and S and the paired gain (relative to baseline)."""
    raw = R[R['mode'] == baseline].pivot_table(index='cell_type', columns='r', values='A')
    rawS = R[R['mode'] == baseline].pivot_table(index='cell_type', columns='r', values='S')
    ceil = R[R['mode'] == baseline].pivot_table(index='cell_type', columns='r', values='ceil')
    out = []
    for mode in [m for m in R['mode'].unique() if m != baseline]:
        sv = R[R['mode'] == mode].pivot_table(index='cell_type', columns='r', values='A').reindex_like(raw)
        sv2 = R[R['mode'] == mode].pivot_table(index='cell_type', columns='r', values='S').reindex_like(rawS)
        d = sv - raw; d2 = sv2 - rawS
        lo, hi = two_level(d, nboot); lo2, hi2 = two_level(d2, nboot)
        out.append(dict(mode=mode, n_class=int(d.notna().any(axis=1).sum()), n_halving=int(d.notna().sum(axis=1).median()),
                        ceiling_median=float(np.median(ceil.median(axis=1))),
                        A_uncorrected=float(np.median(raw.median(axis=1))), A_corrected=float(np.median(sv.median(axis=1))),
                        gain=float(np.median(d.median(axis=1))), gain_lo=lo, gain_hi=hi,
                        S_uncorrected=float(np.median(rawS.median(axis=1))), S_corrected=float(np.median(sv2.median(axis=1))),
                        dS=float(np.median(d2.median(axis=1))), dS_lo=lo2, dS_hi=hi2,
                        per_class=pd.DataFrame(dict(ceiling=ceil.median(axis=1), A_uncorrected=raw.median(axis=1), A_corrected=sv.median(axis=1),
                                                    gain=d.median(axis=1), S_uncorrected=rawS.median(axis=1), S_corrected=sv2.median(axis=1)))))
    return out


# Input and command line
def to_log(M, scale):
    X = np.asarray(M, dtype=np.float64)
    if scale == 'log2': return X
    if scale == 'cpm': return np.log2(X + 1)
    lib = X.sum(1, keepdims=True); return np.log2(X / np.maximum(lib, 1) * 1e6 + 1)      # counts


def load_mode(path, table, a, genes, donor_info):
    M, obs = read_matrix(path)
    if table: T = read_sample_table(table, a.sample, a.donor)
    elif obs is not None: T = obs.astype(str)
    else: T = a._ref_table                               # the same sample table as the reference (same sample IDs)
    M = orient(M, T.index); check_ids(M, path, T); common = [s for s in M.index if s in T.index]
    if not common: sys.exit(f'{path}: no sample of the matrix appears in its sample table')
    M = M.loc[common]; T = T.loc[common]
    # blank labels: a blank donor ID is an error; rows whose disease or source label is blank (where the column is given) are left out,
    # so that they are never taken as external healthy donors; a column not given at all is still looked up in the reference table
    if a.donor not in T.columns: sys.exit(f'column "{a.donor}" missing from the sample table of {path}; it has {list(T.columns)}')
    keep = ~is_blank(T[a.disease]).values if a.disease in T.columns else np.ones(len(T), bool)
    if not keep.any(): sys.exit(f'{path}: no valid disease labels in column "{a.disease}" of its sample table')
    nd = is_blank(T[a.donor]).values & keep
    if nd.any(): sys.exit(f'{path}: blank or NA-like donor ID in column "{a.donor}" of its sample table ({int(nd.sum())} row(s)); give every row its donor')
    if a.source in T.columns: keep = keep & ~is_blank(T[a.source]).values
    if not keep.any(): sys.exit(f'{path}: no row with a source label in column "{a.source}" of its sample table')
    if not keep.all():
        print(f'  {path}: {int((~keep).sum())} row(s) without a disease or source label left out'); M = M.loc[keep]; T = T.loc[keep]
    ctc = resolve_cell_type(a, T.columns, f'the sample table of {path}')
    pm = pd.DataFrame({'donor': T[a.donor].astype(str).values,
                       'ct': T[ctc].astype(str).values if ctc else 'all'})
    if a.disease in T.columns: pm['disease'] = T[a.disease].astype(str).values
    if a.source in T.columns: pm['src'] = T[a.source].astype(str).values
    # roles from the corrected table's own disease and source columns; if absent, from the reference table
    pm['role'] = roles(pm, donor_info, a.evaluated_source, a.target, a.normal)
    if 'disease' not in pm or 'src' not in pm:
        unk = ~pm.donor.isin(donor_info['src'].index)
        if unk.any():
            print(f'  {path}: {pm.donor[unk].nunique()} donor(s) not in the reference table and no disease/source columns in the '
                  f'corrected sample table: their rows are ignored (add disease and source columns to keep them)')
    miss = [g for g in genes if g not in M.columns]
    gi = [g for g in genes if g in M.columns]
    X = to_log(M[gi].values if a.scale != 'counts' else M.values, a.scale)
    if a.scale == 'counts': X = X[:, [list(M.columns).index(g) for g in gi]]
    if not np.isfinite(X).all(): sys.exit(f'{path}: the matrix contains missing or non-finite values; remove or fill them before analysis')
    return X, pm.drop(columns=[c for c in ('disease', 'src') if c in pm]), gi, len(miss)


def cmd_evaluate(a):
    if not a.reference or not a.corrected: sys.exit(f'usage: {NAME} evaluate <reference counts> [<sample table>] --corrected FILE ... (see --help)')
    C, T = load_pair(a.reference, a.table, a); a._ref_table = T
    meta = meta_frame(T, a)
    S = C.loc[meta.index].values
    if a.reference_normalized: Lref = np.asarray(S, np.float64); genes = list(C.columns)
    else: Lref, det = log_cpm(S); genes = list(C.columns[det])
    meta = meta.reset_index(drop=True)
    donor_info = {'disease': meta.drop_duplicates('donor').set_index('donor').disease, 'src': meta.drop_duplicates('donor').set_index('donor').src}
    B, D = a.evaluated_source, a.target
    if B not in set(meta.src): sys.exit(f'evaluated source "{B}" not in the reference table')
    modes, ngenes = {}, None
    files = [('uncorrected', a.baseline, a.baseline_table)] if a.baseline else []
    for i, f in enumerate(a.corrected):
        files.append((a.labels[i] if a.labels and i < len(a.labels) else f'corrected_{i + 1}', f, a.corrected_table))
    for name, f, t in files:
        X, pm, gi, nmiss = load_mode(f, t, a, genes, donor_info)
        if ngenes is None: ngenes = gi
        elif gi != ngenes: sys.exit('corrected matrices must share genes')
        modes[name] = (X, pm)
        if nmiss: print(f'  {f}: {nmiss} reference gene(s) absent; scoring on the {len(gi)} shared genes')
    gidx = [genes.index(g) for g in ngenes]; Lref = Lref[:, gidx]
    if not a.baseline:   # uncorrected baseline = the reference pseudobulk itself (the pooled-control estimate available to the user)
        pm0 = pd.DataFrame({'donor': meta.donor.values, 'ct': meta.ct.values}); pm0['role'] = roles(meta, donor_info, B, D, a.normal)
        modes = {'uncorrected': (Lref, pm0), **modes}
    restrict = None
    if a.restrict_reference_to_corrected:
        first = [k for k in modes if k != 'uncorrected'][0]; pm = modes[first][1]; restrict = set(pm.donor[pm.role == 'affected'])
    roles_c = modes[[k for k in modes if k != 'uncorrected'][0]][1].role.value_counts().to_dict()
    print(f'\n{NAME} evaluate | evaluated source "{B}" | disease "{D}" | genes {len(ngenes):,} | corrected rows: affected '
          f'{roles_c.get("affected", 0)}, external healthy {roles_c.get("ext", 0)}, withheld healthy {roles_c.get("hidden", 0)}')
    if a.outside_validated:
        print("!! OUTSIDE THE CONDITIONS OF THE PAPER'S BENCHMARK (gate overridden with --force).")
    R, cts = score(Lref, meta, B, D, modes, a.normal, a.draw, a.halvings, a.min_donors, restrict)
    result = dict(tool=NAME, version=VERSION, evaluated_source=B, disease=D, outside_validated=bool(a.outside_validated),
                  cell_classes=cts)
    if len(R) and R['mode'].nunique() == len(modes):
        summ = summarize(R, 'uncorrected', a.n_boot)
        print('\n' + '=' * 110)
        print(f'Within-source reference available in {len(cts)} cell class(es): {", ".join(cts)}')
        print(f'{a.halvings} fixed halvings per class shared by all outputs; paired differences; 95% intervals from a two-level '
              f'bootstrap over classes and halvings ({a.n_boot} draws)')
        print('=' * 110)
        for s in summ:
            print(f'\n[{s["mode"]}]  ceiling C (median over classes) {s["ceiling_median"]:.2f}')
            print(f'  (i)  laboratory effect left: sham alignment S {s["S_uncorrected"]:.2f} -> {s["S_corrected"]:.2f}; '
                  f'paired change {s["dS"]:+.2f} ({s["dS_lo"]:+.2f} to {s["dS_hi"]:+.2f})')
            print(f'  (ii) disease recovered: agreement A {s["A_uncorrected"]:.2f} -> {s["A_corrected"]:.2f}; '
                  f'paired gain {s["gain"]:+.2f} ({s["gain_lo"]:+.2f} to {s["gain_hi"]:+.2f})')
            pc = s['per_class'].round(2); pc.index.name = 'cell class'
            print('  per class:\n' + '\n'.join('    ' + l for l in pc.to_string().splitlines()))
        result['summary'] = [{k: v for k, v in s.items() if k != 'per_class'} | {'per_class': s['per_class'].reset_index().to_dict('records')} for s in summ]
    else:
        Sx = score_sham_only(modes, a.min_donors)
        print('\n' + '=' * 110)
        print('No within-source reference: the evaluated source lacks >= {0} affected and >= {0} withheld healthy donors in any '
              'cell class with >= {0} external healthy donors.'.format(a.min_donors))
        print('(ii) how much of the disease the correction recovered CANNOT be scored on these data.')
        print('=' * 110)
        if len(Sx):
            P = Sx.pivot_table(index='cell_type', columns='mode', values='S')
            print('(i) laboratory effect left, sham alignment S per class (all withheld healthy donors vs external healthy, '
                  'against the pooled-control estimate):')
            print('\n'.join('    ' + l for l in P.round(2).to_string().splitlines()))
            med = P.median(); print('    median: ' + ', '.join(f'{k} {v:.2f}' for k, v in med.items()))
            print('  A fall in S says the source effect shown by the withheld healthy donors was removed; it does not say the disease was kept '
                  '(centring removed nearly all of it in the paper, and all of the disease with it).')
            result['sham_only'] = Sx.to_dict('records')
        else:
            print('(i) cannot be scored either: no withheld healthy donors of the evaluated source are in the corrected output.')
    if a.rows_out and len(R): R.to_csv(a.rows_out, sep='\t', index=False); print(f'per (output, class, halving) rows written to {a.rows_out}')
    if a.json: json.dump(result, open(a.json, 'w'), indent=1, default=float); print(f'machine-readable output written to {a.json}')
    return result


def add_parser(sub):
    c = sub.add_parser('evaluate', help="score a corrected output: laboratory effect removed (S) and disease recovered (A, paired gain)")
    c.add_argument('reference', nargs='?', help='uncorrected pseudobulk (raw counts, or log with --reference-normalized) holding the '
                                                "evaluated source's affected and withheld healthy donors and the external healthy donors")
    c.add_argument('table', nargs='?', help='sample table of the reference (donor, disease, source, cell_type)')
    c.add_argument('--corrected', nargs='+', help='corrected pseudobulk(s) per donor x cell type (several = e.g. training seeds)')
    c.add_argument('--labels', nargs='*', default=None, help='names for the corrected outputs')
    c.add_argument('--corrected-table', default=None, help='sample table of the corrected matrix (donor, cell_type; default: the reference table)')
    c.add_argument('--scale', choices=['log2', 'cpm', 'counts'], default='log2', help='scale of the corrected matrices (default log2(x+1)-like)')
    c.add_argument('--baseline', default=None, help='uncorrected comparator on the same footing as the corrected output (default: the reference pseudobulk)')
    c.add_argument('--baseline-table', default=None)
    c.add_argument('--evaluated-source', required=False, help='the disease source whose healthy donors were withheld')
    c.add_argument('--disease', dest='target', help='disease label of the evaluated cohort')
    c.add_argument('--normal', default='normal')
    add_table_args(c)
    c.add_argument('--reference-normalized', action='store_true', help='reference matrix is already log2(CPM+1)')
    c.add_argument('--restrict-reference-to-corrected', action='store_true',
                   help="build the reference only from affected donors present in the corrected output (the paper's subsampling runs)")
    c.add_argument('--min-donors', type=int, default=MIN_DONORS)
    c.add_argument('--halvings', type=int, default=NSPLIT)
    c.add_argument('--draw', type=int, default=0, help='offset of the halving seed (paper: 20261027 + draw)')
    c.add_argument('--n-boot', type=int, default=NBOOT)
    c.add_argument('--json', default=None)
    c.add_argument('--rows-out', default=None)
    c.set_defaults(outside_validated=False)
