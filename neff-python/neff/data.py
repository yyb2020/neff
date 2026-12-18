"""Read the pseudobulk matrix and the sample table; pseudobulk normalization."""
import sys
import numpy as np, pandas as pd

DETECT = 0.30              # detection filter: fraction of samples with CPM>1 ≥30%
CPM_MIN = 1.0
NA_LIKE = ('', 'nan', 'NaN', 'NA', 'None')


def is_blank(s):
    """Blank or NA-like labels, the one test used by every command: missing values, empty strings,
    whitespace and the tokens in NA_LIKE. Returns a boolean Series on the index of s."""
    s = s if isinstance(s, pd.Series) else pd.Series(np.asarray(s, dtype=object))
    return s.isna() | s.astype('string').str.strip().isin(NA_LIKE).fillna(False).astype(bool)


def _sep(path):
    return '\t' if path.lower().endswith(('.tsv', '.tsv.gz', '.txt', '.txt.gz')) else ','


def log_cpm(S):
    """S: samples × genes raw counts → (L = log2(CPM+1) for detected genes only, detection mask).
    The CPM library size is the sum of all gene counts of the sample (before filtering); the detection filter is computed over all samples passed in."""
    S = np.asarray(S, dtype=np.float64)
    lib = S.sum(1, keepdims=True); CPM = S / np.maximum(lib, 1) * 1e6
    det = (CPM > CPM_MIN).mean(0) >= DETECT
    return np.log2(CPM[:, det] + 1), det


def read_matrix(path):
    """Return (matrix DataFrame, obs or None). For CSV/TSV/parquet the first column holds the row names; for .h5ad, X (samples × genes) and obs are read."""
    if path.lower().endswith('.h5ad'):
        try: import anndata
        except ImportError: sys.exit('reading .h5ad needs the anndata package (pip install anndata)')
        ad = anndata.read_h5ad(path)
        X = ad.X.toarray() if hasattr(ad.X, 'toarray') else np.asarray(ad.X)
        obs = ad.obs.copy(); obs.index = obs.index.astype(str)
        return pd.DataFrame(X, index=ad.obs_names.astype(str), columns=ad.var_names.astype(str)), obs
    if path.lower().endswith('.parquet'):
        M = pd.read_parquet(path)
    else:
        sep = _sep(path)
        M = pd.read_csv(path, sep=sep, index_col=0)
        # the header as written (pandas renames repeated labels); it may or may not hold a field for the first column
        h = pd.read_csv(path, sep=sep, header=None, nrows=1, dtype=str, keep_default_na=False).iloc[0].tolist()
        h = h[len(h) - M.shape[1]:] if len(h) >= M.shape[1] else h
        if len(set(h)) != len(h):
            sys.exit(f'{path}: duplicate column labels in the header ({", ".join(sorted({x for x in h if h.count(x) > 1})[:5])}); make them unique')
        if pd.api.types.is_numeric_dtype(M.index):
            # row names that look like numbers: take the first field of every row as text, so that leading zeros survive
            ids = pd.read_csv(path, sep=sep, header=None, skiprows=1, usecols=[0], dtype=str, keep_default_na=False).iloc[:, 0]
            if len(ids) == len(M): M.index = ids.to_numpy()
    M.index = M.index.astype(str); M.columns = M.columns.astype(str)
    return M, None


def read_sample_table(path, sample_col, donor_col):
    T = pd.read_csv(path, sep=_sep(path), dtype=str, keep_default_na=False)
    sc = sample_col if sample_col in T.columns else donor_col
    if sc not in T.columns: sys.exit(f'sample table needs a "{sample_col}" or "{donor_col}" column; it has {list(T.columns)}')
    if T[sc].duplicated().any():
        sys.exit(f'sample IDs in column "{sc}" are not unique; give one row per pseudobulk sample (use --sample)')
    T = T.set_index(sc, drop=(sc != donor_col)); T.index = T.index.astype(str)
    return T


def check_ids(M, path, T=None):
    """Sample IDs and feature names must be unique and sample IDs present: a repeated label would misalign expression and groups."""
    some = lambda ix: ', '.join(map(str, pd.unique(ix[ix.duplicated()])[:5]))
    if not M.index.is_unique: sys.exit(f'{path}: duplicate sample IDs in the matrix ({some(M.index)}); give each pseudobulk sample its own ID')
    if not M.columns.is_unique: sys.exit(f'{path}: duplicate feature names in the matrix ({some(M.columns)}); make them unique')
    if any(pd.isna(s) or str(s).strip() in ('', 'nan') for s in M.index): sys.exit(f'{path}: blank sample ID in the matrix')
    if T is not None and not T.index.is_unique: sys.exit(f'{path}: duplicate sample IDs in the sample table ({some(T.index)})')


def finite_values(C, path):
    """Every value of the matrix must be a finite number."""
    try: V = C.to_numpy(dtype=np.float64)
    except (TypeError, ValueError): sys.exit(f'{path}: the matrix contains non-numeric values')
    bad = int((~np.isfinite(V)).sum())
    if bad: sys.exit(f'{path}: the matrix contains {bad} missing or non-finite value(s); remove or fill them before analysis')


def resolve_cell_type(a, columns, where='the sample table'):
    """--cell-type omitted: the column called "cell_type" if present, otherwise None (one stratum). A name given on the command line must exist."""
    ct = getattr(a, 'cell_type', None)
    if ct is None: return 'cell_type' if 'cell_type' in columns else None
    if ct not in columns: sys.exit(f'column "{ct}" (--cell-type) missing from {where}; it has {list(columns)}')
    return ct


def orient(M, ids):
    """Orient the matrix as samples × genes: whichever axis overlaps more with the sample IDs is the sample axis."""
    ids = set(ids)
    return M.T if len(set(M.columns) & ids) > len(set(M.index) & ids) else M


def load_pair(matrix_path, table_path, a):
    """Matrix + sample table → (samples × genes DataFrame, sample table), keeping only samples present in both."""
    M, obs = read_matrix(matrix_path)
    if table_path: T = read_sample_table(table_path, a.sample, a.donor)
    elif obs is not None: T = obs.astype(str)
    else: sys.exit(f'{matrix_path}: a sample table is required unless the matrix is an .h5ad with obs')
    M = orient(M, T.index)
    check_ids(M, matrix_path, T)
    common = [s for s in M.index if s in T.index]
    if not common: sys.exit(f'{matrix_path}: no sample of the matrix appears in the sample table')
    miss = len(M.index) - len(common)
    if miss: print(f'  {miss} sample(s) of {matrix_path} not in the sample table, ignored')
    C = M.loc[common]; finite_values(C, matrix_path)
    return C, T.loc[common]


def meta_frame(T, a, need=('donor', 'disease', 'source')):
    """Sample table → standard columns donor / disease / src / ct / tissue; samples without a source are dropped."""
    colmap = dict(donor=a.donor, disease=a.disease, source=a.source)
    for k in need:
        if colmap[k] not in T.columns: sys.exit(f'column "{colmap[k]}" missing from the sample table; it has {list(T.columns)}')
    meta = pd.DataFrame({'donor': T[a.donor].astype(str).values,
                         'disease': T[a.disease].astype(str).values if a.disease in T.columns else '',
                         'src': T[a.source].astype(str).values if a.source in T.columns else ''}, index=T.index)
    if getattr(a, 'tissue', None) and a.tissue not in T.columns:
        sys.exit(f'column "{a.tissue}" (--tissue) missing from the sample table; it has {list(T.columns)}')
    ctc = resolve_cell_type(a, T.columns)
    meta['ct'] = T[ctc].astype(str).values if ctc else 'all'
    meta['tissue'] = T[a.tissue].astype(str).values if getattr(a, 'tissue', None) else ''
    if 'disease' in need:   # samples without a disease label are left out and counted, like those without a source
        keep = ~is_blank(meta.disease)
        if (~keep).sum():
            print(f'  {int((~keep).sum())} sample(s) of {int(meta.donor[~keep.values].nunique())} donor(s) without a disease label left out')
            meta = meta[keep.values]
        if not len(meta): sys.exit(f'no valid disease labels in column "{a.disease}" of the sample table: every sample is blank or NA-like')
    if is_blank(meta.donor).any():
        sys.exit(f'blank or NA-like donor ID in column "{a.donor}" of the sample table; give every sample its donor')
    if 'source' in need:
        keep = ~is_blank(meta.src)
        if (~keep).sum(): print(f'  {int((~keep).sum())} sample(s) without a source dropped')
        meta = meta[keep.values]
        if not len(meta): sys.exit(f'no sample with a source label in column "{a.source}" of the sample table')
    return meta


def add_table_args(c, table_default='sample'):
    c.add_argument('--sample', default=table_default, help='sample-ID column matching the matrix (default "sample"; falls back to --donor)')
    c.add_argument('--donor', default='donor', help='donor column (default "donor")')
    c.add_argument('--disease-col', dest='disease', default='disease', help='disease column (default "disease")')
    c.add_argument('--source', default='source', help='source / batch column (default "source")')
    c.add_argument('--cell-type', dest='cell_type', default=None,
                   help='cell-type column (default: the column "cell_type" if present, otherwise one stratum; a name given here must exist)')
    c.add_argument('--tissue', default=None, help='optional tissue column; strata become (tissue, cell type)')
