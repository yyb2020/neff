"""Input handling: blank labels, repeated rows, donors in several sources, malformed matrices and misspelled columns
(run with pytest, or `python tests/test_inputs.py [package root]` to print the raw results for the package at that root).

Source labels, rows and the sample column
1. check: a blank source label is not a source; donors without a source are left out and counted.
2. calibrate: the 5 affected donors of a confounded contrast are counted on donors, and several rows of one donor in one stratum are averaged.
3. A sample table without a sample column falls back to the donor column.

Repeated rows, matrices and columns
4. estimate averages repeated rows of a donor before rho, so estimate and calibrate give the same tier.
5. estimate warns, as calibrate does, when a donor appears in two sources.
6. A blank donor ID is an error; records with a blank disease label are left out and counted.
7. check on a table with only healthy donors stops with a message.
8. Matrix input: zero-padded IDs survive; duplicate IDs, repeated header labels and NaN are refused; R-style headers (one field fewer) are read.
9. --tissue or --cell-type naming a missing column is an error; --cell-type omitted means the column cell_type, or one stratum.

Blank labels, shared donor IDs and --tissue
10. One test for blank labels (is_blank): missing values (H5AD categorical), empty, whitespace and NA-like tokens; leading zeros are valid.
11. A blank donor ID is an error in check, estimate, evaluate and correct (correct: 29 donors plus a blank ID do not pass the gate).
12. A table whose disease labels are all blank stops with "no valid disease labels".
13. The same donor ID with different labels in two sources is warned about in check, estimate and calibrate.
14. check --tissue without --cell-type exits with an error.
"""
import argparse, json, os, subprocess, sys, tempfile
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def neff(args, root=ROOT):
    q = subprocess.run([sys.executable, '-s', '-E', '-B', '-m', 'neff'] + args, cwd=root, capture_output=True, text=True)
    return q.returncode, q.stdout + q.stderr


def case_blank_source(root=ROOT):
    d = tempfile.mkdtemp()
    T = pd.DataFrame(dict(donor=[f'p{i}' for i in range(20)] + [f'h{i}' for i in range(20)], disease=['D'] * 20 + ['normal'] * 20,
                          study=[''] * 19 + ['A'] + [''] * 19 + ['A'],
                          batch_lane=['L1', ''] * 20))   # an auto-detected column with blanks that is not the chosen source
    T.to_csv(f'{d}/donors.csv', index=False)
    rc, out = neff(['check', f'{d}/donors.csv', '--batch', 'study', '--donor', 'donor', '--json', f'{d}/out.json'], root)
    J = json.load(open(f'{d}/out.json')) if os.path.exists(f'{d}/out.json') else {}
    r = (J.get('per_disease') or [{}])[0]
    rc2, out2 = neff(['check', f'{d}/donors.csv', '--donor', 'donor', '--json', f'{d}/auto.json'], root)   # auto-detection
    return dict(rc=rc, tier=r.get('tier'), neff_direct=r.get('neff_direct'), n_donor_no_source=J.get('n_donor_no_source'),
                auto_rc=rc2, out=out)


def counts(n, genes, rng, shift=None):
    mu = rng.gamma(2.0, 50.0, genes)
    X = rng.poisson(mu * (1 if shift is None else shift), size=(n, genes))
    return X


def case_rows_vs_donors(root=ROOT, dup=True):
    """Disease D lives in its own source S0 (no healthy donors there: confounded). Three healthy sources of 6 donors give the null.
    D has 3 donors, each with two rows in the same stratum (dup=True), or the 3 averaged profiles (dup=False)."""
    rng = np.random.default_rng(7); G = 300; rows = []; X = []
    for s in ('S1', 'S2', 'S3'):
        for i in range(6):
            rows.append(dict(sample=f'{s}_h{i}', donor=f'{s}_h{i}', disease='normal', source=s, cell_type='T'))
    X.append(counts(18, G, rng))
    for i in range(3):
        for r in range(2 if dup else 1):
            rows.append(dict(sample=f'p{i}_{r}', donor=f'p{i}', disease='D', source='S0', cell_type='T'))
    X.append(counts(6 if dup else 3, G, rng))
    d = tempfile.mkdtemp(); T = pd.DataFrame(rows); T.to_csv(f'{d}/samples.csv', index=False)
    M = pd.DataFrame(np.vstack(X), index=T['sample'], columns=[f'g{j}' for j in range(G)]); M.to_csv(f'{d}/counts.csv')
    rc, out = neff(['calibrate', f'{d}/counts.csv', f'{d}/samples.csv', '--json', f'{d}/out.json'], root)
    J = json.load(open(f'{d}/out.json')) if os.path.exists(f'{d}/out.json') else {}
    u = [x for x in J.get('units', J.get('rows', [])) if x.get('disease') == 'D'] if isinstance(J, dict) else []
    return dict(rc=rc, report=u[0].get('report') if u else None, n_affected_donors=u[0].get('n_affected_donors') if u else None,
                averaged_notice='averaged to one profile per donor' in out, out=out)


def case_no_sample_column(root=ROOT):
    rng = np.random.default_rng(3); G = 200; rows = []
    for s in ('S1', 'S2'):
        for i in range(6):
            rows.append(dict(donor=f'{s}_p{i}', disease='D', source=s, cell_type='T'))
            rows.append(dict(donor=f'{s}_h{i}', disease='normal', source=s, cell_type='T'))
    d = tempfile.mkdtemp(); T = pd.DataFrame(rows); T.to_csv(f'{d}/samples.csv', index=False)
    pd.DataFrame(counts(len(T), G, rng), index=T.donor, columns=[f'g{j}' for j in range(G)]).to_csv(f'{d}/counts.csv')
    rc, out = neff(['calibrate', f'{d}/counts.csv', f'{d}/samples.csv'], root)
    return dict(rc=rc, out=out)


# Repeated rows, matrices and columns
def base(seed=628):
    """Two sources (A, B) of 10 v 10 on the log scale (run with --normalized). The disease raises 50 of 100 genes in both sources;
    the first affected donor of B (row 20) goes the other way."""
    rng = np.random.default_rng(seed)
    T = pd.DataFrame([dict(sample=f'{s}{i}', donor=f'{s}{i}', disease='D' if i < 10 else 'normal', cell_type='T', source=s) for s in 'AB' for i in range(20)])
    X = 5 + rng.normal(0, .05, (40, 100)); X[:10, :50] += 1; X[20:30, :50] += 1; X[20, :50] -= 3
    return T, pd.DataFrame(X, index=T['sample'].values, columns=[f'g{j}' for j in range(100)])


def pair(T, M, cmd, opts=(), root=ROOT, rstyle=False):
    """Write the matrix (samples x genes) and the sample table, run one expression command, return rc, the units of its JSON and the output.
    rstyle: tab-separated with a header one field shorter than the rows, as R's write.table writes it."""
    d = tempfile.mkdtemp(); T.to_csv(f'{d}/samples.csv', index=False)
    if rstyle:
        cp = f'{d}/counts.tsv'
        with open(cp, 'w', newline='') as f:
            f.write('\t'.join(map(str, M.columns)) + '\n'); M.to_csv(f, sep='\t', header=False)
    else:
        cp = f'{d}/counts.csv'; M.to_csv(cp)
    rc, out = neff([cmd, cp, f'{d}/samples.csv', '--normalized', '--json', f'{d}/out.json', *opts], root)
    J = json.load(open(f'{d}/out.json')) if os.path.exists(f'{d}/out.json') else {}
    u = J.get('units', []) if isinstance(J, dict) else []
    return dict(rc=rc, units=[{k: x.get(k) for k in ('tier', 'consistency_rho', 'n_eff_direct', 'n_donors')} for x in u], out=out)


def check_table(T, root=ROOT):
    d = tempfile.mkdtemp(); T.to_csv(f'{d}/samples.csv', index=False)
    rc, out = neff(['check', f'{d}/samples.csv', '--batch', 'source', '--donor', 'donor', '--json', f'{d}/out.json'], root)
    J = json.load(open(f'{d}/out.json')) if os.path.exists(f'{d}/out.json') else {}
    return dict(rc=rc, J=J, out=out)


def _same(x, y, tol=1e-6):
    return (x is None and y is None) or (x is not None and y is not None and abs(x - y) < tol)


def _unit(r):
    return r['units'][0] if r['units'] else {}


def case_repeated_rows(root=ROOT):
    """The reversed donor of B repeated in 7 more rows; estimate and calibrate give the same tier and rho as without the repeats."""
    T, M = base()
    T2 = pd.concat([T] + [T.iloc[[20]]] * 7, ignore_index=True); T2.loc[40:, 'sample'] = [f'rep{i}' for i in range(7)]
    M2 = pd.concat([M] + [M.iloc[[20]]] * 7); M2.index = T2['sample'].values
    r = {f'{c}_{n}': pair(t, m, c, root=root) for c in ('estimate', 'calibrate') for n, t, m in (('base', T, M), ('dup', T2, M2))}
    return dict(rc=max(x['rc'] for x in r.values()), **{k: _unit(v) for k, v in r.items()},
                averaged_notice='averaged to one profile per donor' in r['estimate_dup']['out'], out=r['estimate_dup']['out'])


def case_donors_in_two_sources(root=ROOT):
    T, M = base(); T['donor'] = list(T['donor'].iloc[:20]) * 2
    r = {c: pair(T, M, c, root=root) for c in ('estimate', 'calibrate')}
    return dict(rc=max(x['rc'] for x in r.values()), warned={c: 'appear in more than one source' in x['out'] for c, x in r.items()}, out=r['estimate']['out'])


def case_blank_donor(root=ROOT):
    T, M = base(); T.loc[0, 'donor'] = ''
    c = check_table(T, root); e = pair(T, M, 'estimate', root=root)
    return dict(check_rc=c['rc'], check_msg='donor ID' in c['out'], estimate_rc=e['rc'], estimate_msg='donor ID' in e['out'], out=c['out'])


def case_blank_disease(root=ROOT):
    """Three affected and two healthy donors of A lose their disease label: A is 7 v 8, B 10 v 10."""
    T, M = base(); T.loc[[0, 1, 2, 10, 11], 'disease'] = ''
    c = check_table(T, root); e = pair(T, M, 'estimate', root=root); p = (c['J'].get('per_disease') or [{}])
    return dict(check_rc=c['rc'], n_diseases=len(p), neff_direct=p[0].get('neff_direct'), n_donor_no_disease=c['J'].get('n_donor_no_disease'),
                estimate_rc=e['rc'], estimate_neff=_unit(e).get('n_eff_direct'), estimate_notice='without a disease label' in e['out'], out=c['out'])


def case_only_controls(root=ROOT):
    T, _ = base(); T['disease'] = 'normal'
    c = check_table(T, root)
    return dict(rc=c['rc'], keyerror='KeyError' in c['out'], msg='only healthy donors' in c['out'], out=c['out'])


def case_zero_padded(root=ROOT, rstyle=False):
    T, M = base(); T['sample'] = [f'{i:03d}' for i in range(40)]; M.index = T['sample'].values
    r = pair(T, M, 'estimate', root=root, rstyle=rstyle); b = pair(*base(), 'estimate', root=root)
    return dict(rc=r['rc'], unit=_unit(r), base=_unit(b), out=r['out'])


def case_r_header(root=ROOT):
    T, M = base()
    r = pair(T, M, 'estimate', root=root, rstyle=True); b = pair(T, M, 'estimate', root=root)
    return dict(rc=r['rc'], unit=_unit(r), base=_unit(b), out=r['out'])


def case_duplicate_ids(root=ROOT):
    T, M = base()
    r = pair(T, pd.concat([M.iloc[[0]], M]), 'estimate', root=root)                    # one sample ID twice in the matrix
    M2 = M.copy(); M2.columns = ['g0'] + list(M.columns[:-1])                          # one gene name twice in the header
    h = pair(T, M2, 'estimate', root=root)
    return dict(rc=r['rc'], msg='duplicate sample IDs' in r['out'], header_rc=h['rc'], header_msg='duplicate' in h['out'], out=r['out'])


def case_misspelled_columns(root=ROOT):
    T, M = base()
    t = pair(T, M, 'estimate', ['--tissue', 'badname'], root); c = {k: pair(T, M, k, ['--cell-type', 'badname'], root) for k in ('estimate', 'calibrate')}
    o = pair(T.drop(columns='cell_type'), M, 'estimate', root=root)                    # option omitted and no cell_type column: one stratum
    return dict(tissue_rc=t['rc'], tissue_msg='badname' in t['out'], cell_type_rc={k: v['rc'] for k, v in c.items()},
                cell_type_msg=all('badname' in v['out'] for v in c.values()), omitted_rc=o['rc'], omitted_units=len(o['units']), out=t['out'])


def case_nan(root=ROOT):
    T, M = base(); M.iloc[1, 0] = np.nan
    r = pair(T, M, 'estimate', root=root)
    return dict(rc=r['rc'], msg='non-finite' in r['out'], out=r['out'])


def test_blank_source():
    r = case_blank_source()
    assert r['rc'] == 0 and r['tier'] == 'limited' and abs(r['neff_direct'] - 2) < 1e-9 and r['n_donor_no_source'] == 38, r['out']
    assert r['auto_rc'] == 0


def test_rows_vs_donors():
    a, b = case_rows_vs_donors(dup=True), case_rows_vs_donors(dup=False)
    assert a['rc'] == 0 and a['averaged_notice'] and a['n_affected_donors'] == 3, a['out']
    assert a['report'] == b['report'] and 'nothing' in str(a['report']).lower(), (a['report'], b['report'])


def test_no_sample_column():
    r = case_no_sample_column()
    assert r['rc'] == 0, r['out']


def test_repeated_rows():
    r = case_repeated_rows()
    assert r['rc'] == 0 and r['averaged_notice'], r['out']
    for c in ('estimate', 'calibrate'):   # repeating a donor's row changes nothing
        assert r[f'{c}_dup']['tier'] == r[f'{c}_base']['tier'] and _same(r[f'{c}_dup']['consistency_rho'], r[f'{c}_base']['consistency_rho']), r
    assert r['estimate_dup']['tier'] == r['calibrate_dup']['tier'] and _same(r['estimate_dup']['consistency_rho'], r['calibrate_dup']['consistency_rho']), r


def test_donors_in_two_sources():
    r = case_donors_in_two_sources()
    assert r['rc'] == 0 and r['warned']['estimate'] and r['warned']['calibrate'], r['out']


def test_blank_donor():
    r = case_blank_donor()
    assert r['check_rc'] != 0 and r['check_msg'] and r['estimate_rc'] != 0 and r['estimate_msg'], r['out']


def test_blank_disease():
    r = case_blank_disease(); want = 4 / (1 / 7 + 1 / 8) + 20
    assert r['check_rc'] == 0 and r['n_diseases'] == 1 and abs(r['neff_direct'] - want) < 1e-9 and r['n_donor_no_disease'] == 5, r['out']
    assert r['estimate_rc'] == 0 and r['estimate_notice'] and abs(r['estimate_neff'] - want) < 1e-9, r


def test_only_controls():
    r = case_only_controls()
    assert r['rc'] != 0 and not r['keyerror'] and r['msg'], r['out']


def test_zero_padded_ids():
    for rstyle in (False, True):
        r = case_zero_padded(rstyle=rstyle)
        assert r['rc'] == 0 and r['unit'].get('n_donors') == 40 and r['unit']['tier'] == r['base']['tier'], r['out']
        assert _same(r['unit']['consistency_rho'], r['base']['consistency_rho'], 1e-12), r


def test_r_header():
    r = case_r_header()
    assert r['rc'] == 0 and r['unit'] == r['base'] and r['unit'].get('n_donors') == 40, r['out']


def test_duplicate_ids():
    r = case_duplicate_ids()
    assert r['rc'] != 0 and r['msg'] and r['header_rc'] != 0 and r['header_msg'], r['out']


def test_misspelled_columns():
    r = case_misspelled_columns()
    assert r['tissue_rc'] != 0 and r['tissue_msg'] and all(v != 0 for v in r['cell_type_rc'].values()) and r['cell_type_msg'], r['out']
    assert r['omitted_rc'] == 0 and r['omitted_units'] == 1, r


def test_nan():
    r = case_nan()
    assert r['rc'] != 0 and r['msg'], r['out']


# Blank labels, shared donor IDs and --tissue
BLANKS = ('', '   ', 'NA')


def _imp(root=ROOT):
    if root not in sys.path: sys.path.insert(0, root)


def evaluate_pair(T, M, Tc, root=ROOT):
    """Reference (T, M) and a corrected matrix with the same values and its own sample table Tc; source A is evaluated."""
    d = tempfile.mkdtemp(); T.to_csv(f'{d}/samples.csv', index=False); M.to_csv(f'{d}/ref.csv')
    Tc.to_csv(f'{d}/corr_samples.csv', index=False); M.to_csv(f'{d}/corr.csv')
    rc, out = neff(['evaluate', f'{d}/ref.csv', f'{d}/samples.csv', '--reference-normalized', '--evaluated-source', 'A', '--disease', 'D',
                    '--corrected', f'{d}/corr.csv', '--corrected-table', f'{d}/corr_samples.csv', '--n-boot', '50'], root)
    return dict(rc=rc, out=out)


def case_is_blank(root=ROOT):
    _imp(root)
    try: from neff.data import is_blank
    except ImportError as e: return dict(error=str(e), out='')
    s = pd.Series(pd.Categorical(['d1', np.nan, '007', ' ', 'NA', 'None', '0']))   # a real missing value, as an H5AD categorical gives it
    o = pd.Series(['d1', None, np.nan, '', 'nan', ' x '], dtype=object)
    return dict(cat=is_blank(s).tolist(), obj=is_blank(o).tolist(), out='')


def case_real_missing_donor(root=ROOT):
    """A donor column that is a Categorical with a real missing value, passed through astype(str) as load_pair does with the obs of an h5ad."""
    _imp(root)
    from neff.data import meta_frame
    T, _ = base(); T = T.set_index('sample'); T['donor'] = pd.Categorical(T['donor']); T.iloc[0, T.columns.get_loc('donor')] = np.nan
    a = argparse.Namespace(donor='donor', disease='disease', source='source', cell_type=None, tissue=None)
    try: meta_frame(T.astype(str), a); ex = None
    except SystemExit as e: ex = str(e.code)
    return dict(exit=ex, out=ex or '')


def case_h5ad_missing_donor(root=ROOT):
    try: import anndata
    except ImportError: return dict(skipped=True, out='')
    T, M = base(); obs = T.set_index('sample'); obs['donor'] = pd.Categorical(obs['donor']); obs.iloc[0, obs.columns.get_loc('donor')] = np.nan
    d = tempfile.mkdtemp(); anndata.AnnData(X=M.values.astype(np.float32), obs=obs, var=pd.DataFrame(index=M.columns)).write_h5ad(f'{d}/pb.h5ad')
    rc, out = neff(['estimate', f'{d}/pb.h5ad', '--normalized'], root)
    return dict(skipped='needs the anndata package' in out, rc=rc, msg='donor ID' in out, out=out)


def case_blank_donor_tokens(root=ROOT):
    """An empty, a whitespace and an "NA" donor ID in check, estimate and the corrected table of evaluate."""
    res = {}; last = ''
    for tok in BLANKS:
        T, M = base(); Tb = T.copy(); Tb.loc[0, 'donor'] = tok
        c = check_table(Tb, root); e = pair(Tb, M, 'estimate', root=root); v = evaluate_pair(T, M, Tb, root); last = v['out']
        res[repr(tok)] = dict(check=(c['rc'], 'donor ID' in c['out']), estimate=(e['rc'], 'donor ID' in e['out']), evaluate=(v['rc'], 'donor ID' in v['out']))
    return dict(res=res, out=last)


def case_correct_blank_donor(root=ROOT):
    """correct: 29 affected donors plus one blank ID and 5 same-protocol healthy donors. The ID check stops the run and the gate does not count the blank."""
    _imp(root)
    from neff.correct import valid_cells, gate
    ren = dict(donor_id='_donor', disease='_dis', dataset_id='_src')
    obs = lambda tok: pd.DataFrame(dict(donor_id=pd.Series([f'a{i:02d}' for i in range(29)] + [tok] + [f'h{i}' for i in range(5)], dtype=object),
                                        disease=['X'] * 30 + ['normal'] * 5, dataset_id=['B'] * 30 + ['P'] * 5))
    a = argparse.Namespace(donor='donor_id', disease='disease', source='dataset_id', evaluated_source='B', target='X', normal='normal',
                           same_protocol_sources=['P'], protocol_cols=[], force=True)
    res = {}
    for tok in BLANKS + (np.nan,):
        o = obs(tok)
        try: valid_cells(o, a); ex = None
        except SystemExit as e: ex = str(e.code)
        res[repr(tok)] = dict(exit=ex, gate=bool(gate(o.rename(columns=ren), a)[0]))
    ok = obs('007')
    return dict(blank=res, valid_all=bool(valid_cells(ok, a).all()), valid_gate=bool(gate(ok.rename(columns=ren), a)[0]), out='')


def case_leading_zero_donors(root=ROOT):
    T, M = base(); T['donor'] = [f'{i:03d}' for i in range(40)]
    c = check_table(T, root); e = pair(T, M, 'estimate', root=root); b = pair(*base(), 'estimate', root=root); v = evaluate_pair(T, M, T, root)
    p = (c['J'].get('per_disease') or [{}])[0]
    return dict(check_rc=c['rc'], n_donor=c['J'].get('n_donor'), neff_direct=p.get('neff_direct'), estimate_rc=e['rc'], unit=_unit(e), base=_unit(b),
                evaluate_rc=v['rc'], out=v['out'])


def case_all_disease_blank(root=ROOT):
    T, M = base(); T['disease'] = ''
    c = check_table(T, root); e = pair(T, M, 'estimate', root=root)
    return dict(check_rc=c['rc'], check_msg='no valid disease labels' in c['out'], estimate_rc=e['rc'], estimate_msg='no valid disease labels' in e['out'], out=c['out'])


def case_same_id_other_label(root=ROOT):
    """The affected donors of A and the healthy donors of B carry the same IDs: the labels differ between the two sources."""
    T, M = base(); T.loc[30:39, 'donor'] = T['donor'].iloc[:10].values
    c = check_table(T, root); r = {k: pair(T, M, k, root=root) for k in ('estimate', 'calibrate')}
    return dict(rc=max([c['rc']] + [x['rc'] for x in r.values()]),
                warned=dict(check='appear in more than one level' in c['out'], **{k: 'appear in more than one source' in x['out'] for k, x in r.items()}),
                listed=(c['J'].get('multi_source_donors') or {}).get('A0'), out=c['out'])


def case_tissue_alone(root=ROOT):
    T, _ = base(); T['tissue'] = 'lung'; d = tempfile.mkdtemp(); T.to_csv(f'{d}/samples.csv', index=False)
    arg = ['check', f'{d}/samples.csv', '--batch', 'source', '--donor', 'donor']
    rc1, o1 = neff(arg + ['--tissue', 'tissue'], root); rc2, o2 = neff(arg + ['--tissue', 'nosuch'], root)
    rc3, o3 = neff(arg + ['--tissue', 'tissue', '--cell-type', 'cell_type'], root)
    return dict(alone_rc=rc1, alone_msg='--tissue requires --cell-type' in o1, misspelled_rc=rc2, both_rc=rc3, units='Per tissue and cell type' in o3, out=o1)


def test_is_blank():
    r = case_is_blank()
    assert r.get('cat') == [False, True, False, True, True, True, False] and r.get('obj') == [False, True, True, True, True, False], r


def test_real_missing_donor():
    r = case_real_missing_donor()
    assert r['exit'] is not None and 'donor ID' in r['exit'], r
    h = case_h5ad_missing_donor()
    if not h.get('skipped'): assert h['rc'] != 0 and h['msg'], h['out']


def test_blank_donor_tokens():
    r = case_blank_donor_tokens()
    for tok, q in r['res'].items():
        for cmd, (rc, msg) in q.items(): assert rc != 0 and msg, (tok, cmd, r['out'])


def test_correct_blank_donor():
    r = case_correct_blank_donor()
    for tok, q in r['blank'].items(): assert q['exit'] is not None and 'donor ID' in q['exit'] and not q['gate'], (tok, q)
    assert r['valid_all'] and r['valid_gate'], r


def test_leading_zero_donors():
    r = case_leading_zero_donors()
    assert r['check_rc'] == 0 and r['n_donor'] == 40 and abs(r['neff_direct'] - 40) < 1e-9, r
    assert r['estimate_rc'] == 0 and r['unit'] == r['base'] and r['evaluate_rc'] == 0, r['out']


def test_all_disease_blank():
    r = case_all_disease_blank()
    assert r['check_rc'] != 0 and r['check_msg'] and r['estimate_rc'] != 0 and r['estimate_msg'], r['out']


def test_same_id_other_label():
    r = case_same_id_other_label()
    assert r['rc'] == 0 and all(r['warned'].values()) and r['listed'] == ['A', 'B'], (r['warned'], r['listed'], r['out'])


def test_tissue_alone():
    r = case_tissue_alone()
    assert r['alone_rc'] != 0 and r['alone_msg'] and r['misspelled_rc'] != 0 and r['both_rc'] == 0 and r['units'], r


if __name__ == '__main__':
    root = sys.argv[1] if len(sys.argv) > 1 else ROOT
    for f in (case_blank_source, lambda root: case_rows_vs_donors(root, True), lambda root: case_rows_vs_donors(root, False), case_no_sample_column,
              case_repeated_rows, case_donors_in_two_sources, case_blank_donor, case_blank_disease, case_only_controls, case_zero_padded,
              lambda root: case_zero_padded(root, True), case_r_header, case_duplicate_ids, case_misspelled_columns, case_nan,
              case_is_blank, case_real_missing_donor, case_h5ad_missing_donor, case_blank_donor_tokens, case_correct_blank_donor, case_leading_zero_donors,
              case_all_disease_blank, case_same_id_other_label, case_tissue_alone):
        r = f(root); o = r.pop('out'); print(getattr(f, '__name__', 'case'), r); print('   ', o.strip().splitlines()[-1][:200] if o.strip() else '')
