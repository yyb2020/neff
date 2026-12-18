"""correct subcommand (optional, pip install neff[dl]): a gated scVI wrapper that runs one "correction" with the paper's protocol, then runs evaluate automatically.

The nested model uses the source as the batch key.
  training set = affected cells of the evaluated source B + healthy cells of the other sources; all of B's own healthy cells are withheld (not used in training).
  scvi.model.SCVI.setup_anndata(batch_key=source); SCVI(n_latent=20); train(max_epochs=60, early_stopping=False); two seeds (0, 1).
  Decoding: get_normalized_expression(transform_batch=all sources of the training set, library_size=1e6), i.e. averaged over sources;
        withheld healthy cells pass through the same model with their own source labels. Per (donor, cell class) the cell mean, log2(x+1),
        is the corrected pseudobulk.
  Uncorrected baseline: (donor, class) mean of per-cell CPM, log2(x+1).
  Cell caps: ≤120 affected donors (random, seed 20261021), ≤150 cells per (donor, class).
  Reference pseudobulk: counts of all cells summed per (donor, class) (≥50 cells), CPM, 30% detection filter, log2(CPM+1); the gene space is its detected genes.
Training donors are counted after cell-class selection and subsampling. Outputs from an overridden gate carry the suffix "_outside_benchmark".
  1) ≥ 30 affected donors in B (MSSM affected donors subsampled, every run scored against one fixed reference: median gain 0.15 (0.10–0.22)
     at 30, 0.17 at 60, 0.19–0.23 at 120;
     SEA-AD, 39 donors, gains 0.16 and 0.19; lung, Kaminski pulmonary fibrosis, 32 donors, 0.19, scored before pairing;
     no gain in lung with 12 and 17 donors);
  2) ≥ 5 healthy donors in the external pool processed under the same protocol as B (declared by the user with --same-protocol-sources; the tool can
     list candidates from the metadata, but the user must confirm them).
scvi-tools is imported only inside this module's functions: the core commands do not depend on it."""
import os, sys, json
import numpy as np, pandas as pd

from . import NAME, VERSION
from .data import is_blank

MIN_AFFECTED = 30
MIN_SAME_PROTOCOL = 5
PAPER_NUMBERS = """What the paper measured (generative model with a batch term, evaluated source's own healthy donors withheld):
  brain, PsychAD MSSM, 106 affected donors, pool including same-consortium healthy donors: paired gain in agreement 0.19 and 0.20
    (two seeds).
  same cohort, pool restricted to the 44 SEA-AD healthy donors (no same-protocol controls): gains 0.09 and 0.07.
  MSSM affected donors subsampled, every run scored against one fixed reference from affected donors outside all training sets:
    median gain 0.15 at 30 donors (0.10 to 0.22 across draws and seeds), 0.17 at 60, 0.19 to 0.23 at 120 (drawn from all 447 MSSM donors with Alzheimer disease) and in the full run of 106.
  SEA-AD, 39 affected donors: gains 0.16 and 0.19; returning half its own healthy donors to training did not raise the gain.
  lung, scored before pairing: fibrosis in the Kaminski study (32 donors) 0.19; no gain for 17 donors (COPD) or 12
    (fibrosis, Banovich study)."""
OUTSIDE = "OUTSIDE THE CONDITIONS OF THE PAPER'S BENCHMARK"


def _obs_col(obs, k):
    if k not in obs.columns: sys.exit(f'column "{k}" not in obs; obs has {list(obs.columns)[:40]}')
    return obs[k].astype(str).values


def protocol_candidates(obs, B, cols, normal):
    """Find external sources that may share B's protocol, from metadata columns (assay, suspension_type, consortium, etc.) (candidates only; the user must confirm them)."""
    cols = [c for c in cols if c in obs.columns]
    if not cols: return [], []
    b = obs[obs._src == B]
    sig = {c: b[c].astype(str).mode().iloc[0] for c in cols}
    out = []
    for s, g in obs[(obs._src != B) & (obs._dis == normal)].groupby('_src'):
        if all(g[c].astype(str).mode().iloc[0] == v for c, v in sig.items()):
            out.append((s, g._donor.nunique()))
    return out, [f'{c}={v}' for c, v in sig.items()]


def valid_cells(obs, a):
    """Cells kept for the run (boolean array). Cells without a disease or source label are left out; a blank donor ID among the
    labelled cells is an error, also with --force."""
    for k in (a.donor, a.disease, a.source):
        if k not in obs.columns: sys.exit(f'column "{k}" not in obs; obs has {list(obs.columns)[:40]}')
    keep = ~is_blank(obs[a.disease]).values
    if not keep.any(): sys.exit(f'no valid disease labels in column "{a.disease}": every cell is blank or NA-like')
    nd = is_blank(obs[a.donor]).values & keep
    if nd.any(): sys.exit(f'blank or NA-like donor ID in column "{a.donor}" ({int(nd.sum()):,} cell(s)); give every cell its donor (--force does not bypass this)')
    keep = keep & ~is_blank(obs[a.source]).values
    if not keep.any(): sys.exit(f'no cell with a source label in column "{a.source}"')
    return keep


def gate(obs, a, *, training=None):
    """Count unique training donors. Validate declared sources against the full input."""
    pool = obs if training is None else training
    B, D = a.evaluated_source, a.target
    nA = pool.loc[(pool._src == B) & (pool._dis == D) & ~is_blank(pool._donor), "_donor"].nunique()
    reasons, ok = [], True
    if nA < MIN_AFFECTED:
        ok = False; reasons.append(f'{nA} affected donors in "{B}" (< {MIN_AFFECTED})')
    else:
        reasons.append(f'{nA} affected donors in "{B}" (>= {MIN_AFFECTED})')
    if a.same_protocol_sources:
        bad = [s for s in a.same_protocol_sources if s == B or s not in set(obs._src)]
        if bad: sys.exit(f'--same-protocol-sources: unknown or evaluated source(s) {bad}')
        nS = pool.loc[pool._src.isin(a.same_protocol_sources) & (pool._dis == a.normal) & ~is_blank(pool._donor), "_donor"].nunique()
        if nS < MIN_SAME_PROTOCOL:
            ok = False; reasons.append(f'{nS} healthy donors in the declared same-protocol source(s) {a.same_protocol_sources} (< {MIN_SAME_PROTOCOL})')
        else:
            reasons.append(f'{nS} healthy donors in the declared same-protocol source(s) {a.same_protocol_sources} (>= {MIN_SAME_PROTOCOL})')
    else:
        ok = False
        cand, sig = protocol_candidates(pool, B, a.protocol_cols, a.normal)
        msg = 'no same-protocol external healthy donors declared (--same-protocol-sources)'
        if cand:
            msg += f'; candidates matching "{B}" on {", ".join(sig)}: ' + ', '.join(f'{s} ({n} healthy donors)' for s, n in cand)
            msg += ' -- confirm them only if they were processed under the same protocol (same consortium / laboratory pipeline)'
        else:
            msg += f'; no external source matches "{B}" on the metadata columns {a.protocol_cols}'
        reasons.append(msg)
    return ok, reasons


def _groups(donor, ct):
    key = pd.Series(donor).astype(str) + '|' + pd.Series(ct).astype(str); codes, uniq = pd.factorize(key)
    mp = pd.DataFrame([k.split('|', 1) for k in uniq], columns=['donor', 'ct']); return codes, mp


def pb_raw_cpm(X, donor, ct):
    """Uncorrected baseline: (donor, class) mean of per-cell CPM, log2(x+1)."""
    import scipy.sparse as sp
    codes, mp = _groups(donor, ct); lib = np.asarray(X.sum(1)).ravel(); lib[lib == 0] = 1
    Xn = sp.diags(1e6 / lib) @ X; G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(mp), len(codes)))
    cnt = np.asarray(G.sum(1)).ravel(); return np.log2(np.asarray((G @ Xn).todense()) / cnt[:, None] + 1), mp


def pb_sum_counts(X, donor, ct, min_cells):
    """Reference pseudobulk: counts summed per (donor, class), keeping only (donor, class) groups with ≥ min_cells cells."""
    import scipy.sparse as sp
    codes, mp = _groups(donor, ct); G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(mp), len(codes)))
    cnt = np.asarray(G.sum(1)).ravel(); S = np.asarray((G @ X).todense()); keep = cnt >= min_cells
    return S[keep], mp[keep].reset_index(drop=True)


def pb_model(model, adata, donor, ct, tb, chunk=20000):
    """Pseudobulk of corrected expression: takes normalized expression in chunks (transform_batch = all sources, averaged) and accumulates it per (donor, class)."""
    codes, mp = _groups(donor, ct); acc = np.zeros((len(mp), adata.n_vars)); cnt = np.zeros(len(mp))
    for s0 in range(0, adata.n_obs, chunk):
        idx = np.arange(s0, min(s0 + chunk, adata.n_obs))
        E = model.get_normalized_expression(adata, indices=idx, transform_batch=tb, library_size=1e6, return_numpy=True)
        np.add.at(acc, codes[idx], E); np.add.at(cnt, codes[idx], 1); del E
    return np.log2(acc / cnt[:, None] + 1), mp


def cmd_correct(a):
    try:
        import anndata as ad, scipy.sparse as sp
    except ImportError:
        sys.exit(f'`{NAME} correct` needs the optional deep-learning extra: pip install "{NAME}[dl]"')
    if not a.cells or not a.evaluated_source or not a.target:
        sys.exit(f'usage: {NAME} correct <cells.h5ad> --evaluated-source SRC --disease LABEL [--same-protocol-sources ...]')
    A0 = ad.read_h5ad(a.cells)
    keep = valid_cells(A0.obs, a)
    if not keep.all():
        print(f'  {int((~keep).sum()):,} cell(s) without a disease or source label left out'); A0 = A0[keep].copy()
    obs = A0.obs.reset_index(drop=True)
    obs['_donor'] = _obs_col(obs, a.donor); obs['_dis'] = _obs_col(obs, a.disease); obs['_src'] = _obs_col(obs, a.source)
    from .data import resolve_cell_type
    ctc = resolve_cell_type(a, obs.columns, 'obs'); obs['_ct'] = _obs_col(obs, ctc) if ctc else 'all'
    B, D = a.evaluated_source, a.target
    if B not in set(obs._src): sys.exit(f'evaluated source "{B}" not in column "{a.source}"')
    print(f'\n{NAME} correct | cells {A0.n_obs:,} | evaluated source "{B}" | disease "{D}"')
    if a.max_cells < 1 or a.max_affected_donors < 1:
        sys.exit('--max-cells and --max-affected-donors must be positive')
    rng = np.random.default_rng(20261021)
    role = np.full(A0.n_obs, '', dtype=object)
    role[((obs._src == B) & (obs._dis == D)).values] = 'affected'
    role[((obs._src != B) & (obs._dis == a.normal)).values] = 'ext'
    role[((obs._src == B) & (obs._dis == a.normal)).values] = 'hidden'
    # Participating cell classes: ≥5 affected donors and ≥5 external healthy donors
    cts = sorted(ct for ct in obs._ct.unique()
                 if obs[(role == 'affected') & (obs._ct == ct).values]._donor.nunique() >= 5
                 and obs[(role == 'ext') & (obs._ct == ct).values]._donor.nunique() >= 5)
    if not cts: sys.exit('no cell class with >= 5 affected and >= 5 external healthy donors')
    # Cell caps: affected donors ≤ max_affected_donors, ≤ max_cells per (donor, class)
    dd = np.array(sorted(obs[role == 'affected']._donor.unique())); rng.shuffle(dd); keepD = set(dd[:a.max_affected_donors])
    sel = (role != '') & obs._ct.isin(cts).values & ((role != 'affected') | obs._donor.isin(keepD).values)
    o2 = obs[sel].sample(frac=1, random_state=0)
    idx = np.sort(o2.groupby(['_donor', '_ct']).head(a.max_cells).index.to_numpy())
    ob = obs.iloc[idx].reset_index(drop=True)
    rl = role[idx]
    tr = (rl == 'affected') | (rl == 'ext')
    hd = rl == 'hidden'
    if not (rl == 'affected').any() or not (rl == 'ext').any():
        sys.exit('training requires both affected and external healthy donors after selection')
    ok, reasons = gate(obs, a, training=ob.loc[tr])
    for r in reasons: print(f'  training gate: {r}')
    outside = False
    if not ok:
        print('\n' + PAPER_NUMBERS)
        if not a.force:
            print(f'\nNot run: the paper measured the gain with >= {MIN_AFFECTED} affected and >= {MIN_SAME_PROTOCOL} same-protocol healthy training donors. '
                  f'Use --force to run outside the benchmark conditions.')
            sys.exit(2)
        outside = True
        print(f'\n!! --force: running {OUTSIDE}.')
    try:
        import scvi, torch
    except ImportError:
        sys.exit(f'`{NAME} correct` needs scvi-tools: pip install "{NAME}[dl]"')
    os.makedirs(a.out_dir, exist_ok=True)
    X = A0.layers[a.layer] if a.layer else A0.X
    X = sp.csr_matrix(X, dtype=np.float32)
    # Reference pseudobulk (all cells, summed counts) and gene space
    keep_all = role != ''
    Sref, mref = pb_sum_counts(X[keep_all], obs._donor.values[keep_all], obs._ct.values[keep_all], a.min_cells)
    from .data import log_cpm
    Lref, det = log_cpm(Sref); genes = np.asarray(A0.var_names.astype(str))[det]
    dinfo = obs[keep_all].drop_duplicates('_donor').set_index('_donor')
    mref['disease'] = mref.donor.map(dinfo._dis).values; mref['source'] = mref.donor.map(dinfo._src).values
    Xs = X[idx][:, det].tocsr()
    print(f'  training cells {int(tr.sum()):,} (affected donors {ob[rl == "affected"]._donor.nunique()}, external healthy donors '
          f'{ob[rl == "ext"]._donor.nunique()} in {ob[rl == "ext"]._src.nunique()} sources); withheld healthy cells {int(hd.sum()):,} '
          f'({ob[hd]._donor.nunique()} donors); classes {cts}; genes {len(genes):,}')
    At = ad.AnnData(X=Xs[tr], obs=pd.DataFrame({'source': ob._src.values[tr], 'donor': ob._donor.values[tr], 'ct': ob._ct.values[tr]}))
    At.var_names = genes; At.obs_names = [f'c{i}' for i in range(At.n_obs)]
    Ah = ad.AnnData(X=Xs[hd], obs=pd.DataFrame({'source': ob._src.values[hd], 'donor': ob._donor.values[hd], 'ct': ob._ct.values[hd]}))
    Ah.var_names = genes; Ah.obs_names = [f'h{i}' for i in range(Ah.n_obs)]
    # Uncorrected baseline (mean of per-cell CPM)
    P0t, m0t = pb_raw_cpm(At.X, At.obs.donor.values, At.obs.ct.values)
    P0h, m0h = pb_raw_cpm(Ah.X, Ah.obs.donor.values, Ah.obs.ct.values) if Ah.n_obs else (np.zeros((0, len(genes))), pd.DataFrame(columns=['donor', 'ct']))
    tag = '_outside_benchmark' if outside else ''
    out = a.out_dir.rstrip('/') + '/'
    d_dis = obs[keep_all].drop_duplicates('_donor').set_index('_donor')._dis; d_src = obs[keep_all].drop_duplicates('_donor').set_index('_donor')._src
    def save(P, m, name):
        # The sample table carries disease/source from the cell metadata: donors without a reference pseudobulk (cells < min_cells) keep their role too (as in the paper)
        sid = [f'{name}_{i}' for i in range(len(m))]
        pd.DataFrame(P, index=sid, columns=genes).to_csv(out + f'{name}{tag}.tsv.gz', sep='\t')
        pd.DataFrame(dict(sample=sid, donor=m.donor.values, cell_type=m.ct.values, disease=m.donor.map(d_dis).values,
                          source=m.donor.map(d_src).values)).to_csv(out + f'{name}{tag}_samples.csv', index=False)
        return out + f'{name}{tag}.tsv.gz', out + f'{name}{tag}_samples.csv'
    f_base = save(np.vstack([P0t, P0h]), pd.concat([m0t, m0h], ignore_index=True), 'uncorrected')
    rid = [f'ref_{i}' for i in range(len(mref))]
    reference = out + f'reference_log2cpm{tag}.tsv.gz'
    reference_samples = out + f'reference{tag}_samples.csv'
    pd.DataFrame(Lref, index=rid, columns=genes).to_csv(reference, sep='\t')
    pd.DataFrame(dict(sample=rid, donor=mref.donor, disease=mref.disease, source=mref.source, cell_type=mref.ct)).to_csv(reference_samples, index=False)
    studies = sorted(At.obs.source.unique()); acc = 'gpu' if (a.accelerator == 'auto' and torch.cuda.is_available()) else ('cpu' if a.accelerator == 'auto' else a.accelerator)
    f_corr, labels = [], []
    for seed in a.seeds:
        scvi.settings.seed = seed
        scvi.model.SCVI.setup_anndata(At, batch_key='source')
        model = scvi.model.SCVI(At, n_latent=a.n_latent)
        model.train(max_epochs=a.max_epochs, early_stopping=False, accelerator=acc)
        Pt, mt = pb_model(model, At, At.obs.donor.values, At.obs.ct.values, studies)
        if Ah.n_obs: Ph, mh = pb_model(model, Ah, Ah.obs.donor.values, Ah.obs.ct.values, studies)
        else: Ph, mh = np.zeros((0, len(genes))), pd.DataFrame(columns=['donor', 'ct'])
        f_corr.append(save(np.vstack([Pt, Ph]), pd.concat([mt, mh], ignore_index=True), f'scvi_seed{seed}')); labels.append(f'scvi_seed{seed}')
        del model
        if torch.cuda.is_available(): torch.cuda.empty_cache()
    json.dump(dict(tool=NAME, version=VERSION, evaluated_source=B, disease=D, outside_validated=outside, gate=reasons, seeds=list(a.seeds),
                   max_epochs=a.max_epochs, n_latent=a.n_latent, classes=cts, max_cells=a.max_cells, max_affected_donors=a.max_affected_donors),
              open(out + f'run{tag}.json', 'w'), indent=1)
    print(f'\ncorrected pseudobulk written to {out} (one file per seed; uncorrected baseline and reference alongside)')
    # Automatic evaluation
    from .evaluate import cmd_evaluate
    import argparse
    ev = argparse.Namespace(reference=reference, table=reference_samples, corrected=[f for f, _ in f_corr],
                            labels=labels, corrected_table=None, scale='log2', baseline=f_base[0], baseline_table=f_base[1],
                            evaluated_source=B, target=D, normal=a.normal, sample='sample', donor='donor', disease='disease', source='source',
                            cell_type='cell_type', tissue=None, reference_normalized=True, restrict_reference_to_corrected=False,
                            min_donors=5, halvings=20, draw=0, n_boot=a.n_boot, json=out + f'evaluate{tag}.json', rows_out=out + f'evaluate_rows{tag}.tsv',
                            outside_validated=outside)
    # Each seed gets its own sample table
    res = []
    for (f, t), lab in zip(f_corr, labels):
        ev.corrected = [f]; ev.labels = [lab]; ev.corrected_table = t; ev.json = out + f'evaluate_{lab}{tag}.json'; ev.rows_out = out + f'evaluate_rows_{lab}{tag}.tsv'
        res.append(cmd_evaluate(ev))
    gains = [s['gain'] for r in res for s in r.get('summary', [])]
    if len(gains) > 1:
        print('\nGain by seed: ' + ', '.join(f'{g:+.2f}' for g in gains) + (f'  [{OUTSIDE}]' if outside else ''))
    return res


def add_parser(sub):
    c = sub.add_parser('correct', help='optional, gated scVI correction with the paper\'s protocol, then evaluate (pip install neff[dl])')
    c.add_argument('cells', nargs='?', help='cell-level .h5ad with raw counts (X or --layer) and obs columns for donor, disease, source, cell type')
    c.add_argument('--evaluated-source', help='the source holding the disease cohort; its healthy donors are withheld from training')
    c.add_argument('--disease', dest='target', help='disease label of the cohort')
    c.add_argument('--normal', default='normal')
    c.add_argument('--donor', default='donor_id'); c.add_argument('--disease-col', dest='disease', default='disease')
    c.add_argument('--source', default='dataset_id'); c.add_argument('--cell-type', dest='cell_type', default=None)   # None: obs column "cell_type" if present
    c.add_argument('--layer', default=None, help='layer holding raw counts (default X)')
    c.add_argument('--same-protocol-sources', nargs='*', default=None,
                   help='external sources whose healthy donors were processed under the same protocol as the evaluated source')
    c.add_argument('--protocol-cols', nargs='*', default=['assay', 'suspension_type', 'consortium', 'collection_id'],
                   help='metadata columns used to suggest same-protocol candidates (suggestions only)')
    c.add_argument('--force', action='store_true', help='override the training donor thresholds and mark outputs with _outside_benchmark')
    c.add_argument('--seeds', nargs='*', type=int, default=[0, 1])
    c.add_argument('--max-epochs', type=int, default=60)
    c.add_argument('--n-latent', type=int, default=20)
    c.add_argument('--max-cells', type=int, default=150, help='cells per (donor, cell class)')
    c.add_argument('--max-affected-donors', type=int, default=120,
                   help='cap before counting training donors (minimum 30 affected and 5 same-protocol healthy donors unless --force)')
    c.add_argument('--min-cells', type=int, default=50, help='cells per (donor, class) for the reference pseudobulk')
    c.add_argument('--accelerator', default='auto')
    c.add_argument('--n-boot', type=int, default=2000)
    c.add_argument('--out-dir', default=f'{NAME}_correct_out')
