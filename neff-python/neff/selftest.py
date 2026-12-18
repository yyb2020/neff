"""Synthetic self-test: designs with known truth. Depends only on numpy/scipy/pandas (scvi not needed).
  n_eff scale: 5v5 → 10, 20v20 → 40, two 5v5 sources → 20; a single-donor bridge edge is flagged by the leave-one-donor-out check.
  calibrate (three tiers, or not graded, by direct-edge n_eff and between-source agreement): 25v25 → adequate; 5v5 (n_eff 10) → limited;
             small batch 12v3 → limited; 100 sources of 4v4 each (direct n_eff 800, no source reaching 40 alone, agreement untestable) → limited;
             two 10v10 sources with consistent disease effects → adequate (high ρ), uncorrelated disease effects → limited (ρ ≤ 0.5);
             connected only through another disease → confounded, with per-gene z; disconnected (strong or no source effects) → confounded;
             only 2 qualifying healthy sources → confounded but nothing reported;
             --batch-is-clinical declared → not graded; the same column undeclared → confounded with a warning (it refines the disease label);
             the same donor in two sources → warning that lists the donor.
  squeeze_var: compared against stored reference values for synthetic variances.
  evaluate: "oracle" correction (subtract the true source effects) → S falls sharply, A gain ≥ 0.1; centring by source → S falls but no
             gain in A (the disease is removed with it); no withheld healthy donors → states that (ii) cannot be scored.
  estimate: the within-source estimate equals least squares with source dummies, its se is 2s/√n_eff, sources holding one group are unused,
             leaving the source out inflates false calls; many 1 v 1 sources reproduce the paired t-test.
  markers: the within-donor estimate equals the paired t-test; a cluster held by one source, with the reference in all, has its true markers
             recovered within donors but not by the unpaired comparison, which is flagged; the three designs (within donors, within sources,
             across sources) are assigned as documented.
  correct gate: affected donors < 30 (MIN_AFFECTED) or no declared same-protocol source → refuse; declared with ≥5 same-protocol healthy donors and ≥30 affected → run."""
import os, io, sys, argparse, tempfile, contextlib
import numpy as np, pandas as pd

from .graph import design_graph, CONS_NOT, CONS_AGREE

# Reference values for three synthetic variance sets (d0, s0², post[0], post[17], post[-1], Σpost).
SQUEEZE_VAR_REF = ((1.6583270501422116, 0.04393119167523264, 0.06965083764484957, 0.022675754943747177, 0.03729940709032985, 53.68266485294876),
                 (5.464772413597993, 0.059768465427977216, 0.06396360123848806, 0.04306457559901179, 0.052092800357688894, 21.956439382208625),
                 (float('inf'), 0.05241379624654075, 0.05241379624654075, 0.05241379624654075, 0.05241379624654075, 15.724138873962229))


def _synthetic_counts(rng, design, G=300, src_sd=0.0, dis_sd=0.5, donor_sd=0.15):
    """design: [(source, disease, n_donor)]. Log scale: baseline + source effect + disease effect + donor noise, then Poisson counts are drawn."""
    base = rng.normal(np.log(1e6 / G), 0.5, G)
    srcs = sorted({s for s, _, _ in design}); dz = sorted({d for _, d, _ in design if d != 'normal'})
    seff = {s: rng.normal(0, src_sd, G) for s in srcs}; deff = {d: rng.normal(0, dis_sd, G) for d in dz}; deff['normal'] = np.zeros(G)
    rows, X, k = [], [], 0
    for s, d, n in design:
        for _ in range(n):
            mu = np.exp(base + seff[s] + deff[d] + rng.normal(0, donor_sd, G)); mu = mu / mu.sum() * 2e6
            X.append(rng.poisson(mu)); rows.append(dict(sample=f'S{k}', donor=f'D{k}', disease=d, source=s, cell_type='T cell')); k += 1
    T = pd.DataFrame(rows)
    return pd.DataFrame(np.array(X).T, index=[f'g{i}' for i in range(G)], columns=T['sample']), T    # genes × samples


def _cli(args):
    from .cli import build_parser
    a = build_parser().parse_args(args)
    with contextlib.redirect_stdout(io.StringIO()) as buf:
        if a.cmd == 'calibrate':
            from .calibrate import cmd_calibrate; out = cmd_calibrate(a)
        else:
            from .evaluate import cmd_evaluate; out = cmd_evaluate(a)
    return out, buf.getvalue()


def selftest(verbose=True):
    say = print if verbose else (lambda *x, **k: None)
    rng = np.random.default_rng(1); ok_all = True
    # n_eff scale and leave-one-donor-out
    g = design_graph({'A': {'X': 5, 'normal': 5}})['X']; g2 = design_graph({'A': {'X': 20, 'normal': 20}})['X']
    g3 = design_graph({'A': {'X': 5, 'normal': 5}, 'B': {'X': 5, 'normal': 5}})['X']
    g4 = design_graph({'A': {'X': 1, 'Y': 3}, 'B': {'Y': 4, 'normal': 6}})['X']
    ok = abs(g['neff_graph'] - 10) < 1e-9 and abs(g2['neff_graph'] - 40) < 1e-9 and abs(g3['neff_graph'] - 20) < 1e-9 and g4['loo_connected'] is False
    ok_all &= ok
    say(f'[{"PASS" if ok else "FAIL"}] n_eff = 4/R_eff: 5v5 -> {g["neff_graph"]:.1f}, 20v20 -> {g2["neff_graph"]:.1f}, two 5v5 sources -> '
        f'{g3["neff_graph"]:.1f}; a disease hanging on one donor is flagged by the leave-one-donor-out check')
    with tempfile.TemporaryDirectory() as td:
        # calibrate: three tiers, or not graded
        from .calibrate import T_INF, T_DESC, T_CAL, T_UNREAD, REPORT_CAL, REPORT_NOTHING
        healthy = [(s, 'normal', 8) for s in ('H1', 'H2', 'H3', 'H4')]
        many = [(f'P{i:03d}', d, 4) for i in range(100) for d in ('X', 'normal')]
        # (name, design, source-effect SD, expected tier, expected report, extra arguments, renaming {original disease name: new disease name})
        cases = [('crossed design (25 v 25 in one source)', [('A', 'X', 25), ('A', 'normal', 25)] + healthy, 0.5, T_INF, None, [], {}),
                 ('crossed but small (5 v 5, n_eff 10)', [('A', 'X', 5), ('A', 'normal', 5)] + healthy, 0.5, T_DESC, None, [], {}),
                 ('small crossed batch (12 v 3, n_eff 9.6)', [('A', 'X', 12), ('A', 'normal', 3)] + healthy, 0.5, T_DESC, None, [], {}),
                 ('100 sources of 4 v 4 (n_eff 800, none 40 alone)', many, 0.5, T_DESC, None, [], {}),
                 ('two 10 v 10 sources, same disease effect', [('A', 'X', 10), ('A', 'normal', 10), ('B', 'X', 10), ('B', 'normal', 10)] + healthy,
                  0.2, T_INF, None, [], {}),
                 ('two 10 v 10 sources, unrelated effects', [('A', 'X', 10), ('A', 'normal', 10), ('B', 'Xb', 10), ('B', 'normal', 10)] + healthy,
                  0.2, T_DESC, None, [], {'Xb': 'X'}),
                 ('connected only through another disease', [('A', 'X', 12), ('A', 'Y', 6), ('B', 'Y', 6), ('B', 'normal', 8)] + healthy,
                  0.5, T_CAL, REPORT_CAL, ['--disease', 'X'], {}),
                 ('disconnected, no source effects', [('A', 'X', 12)] + healthy, 0.0, T_CAL, REPORT_CAL, [], {}),
                 ('disconnected, strong source effects', [('A', 'X', 12)] + healthy, 0.5, T_CAL, REPORT_CAL, [], {}),
                 ('disconnected, only 2 healthy sources', [('A', 'X', 12), ('H1', 'normal', 8), ('H2', 'normal', 8)], 0.0, T_CAL, REPORT_NOTHING, [], {}),
                 ('source column declared the clinical group', [('MILD', 'X', 8), ('SEVERE', 'X', 8), ('HV', 'normal', 10)], 0.3, T_UNREAD, None,
                  ['--batch-is-clinical'], {}),
                 ('same column undeclared (warned)', [('MILD', 'X', 8), ('SEVERE', 'X', 8), ('HV', 'normal', 10)], 0.3, T_CAL, REPORT_NOTHING, [], {})]
        for name, design, ssd, want, want_rep, extra, ren in cases:
            C, T = _synthetic_counts(rng, design, src_sd=ssd)
            if ren: T['disease'] = T.disease.replace(ren)
            cp, tp, gp = os.path.join(td, 'c.tsv'), os.path.join(td, 't.csv'), os.path.join(td, 'g.tsv')
            C.to_csv(cp, sep='\t'); T.to_csv(tp, index=False)
            rows, txt = _cli(['calibrate', cp, tp, '--genes-out', gp] + extra); r = rows[0]
            Gz = pd.read_csv(gp, sep='\t')
            ok = len(rows) == 1 and r['tier'] == want
            if name.startswith('same column undeclared'): ok &= 'rerun with --batch-is-clinical' in txt
            if want == T_CAL and want_rep == REPORT_CAL:     # every gene has a calibrated z; the null and the shrinkage are recorded
                ok &= (r['report'] == REPORT_CAL and len(Gz) > 0 and bool(np.isfinite(Gz.z).all()) and r['n_calibrated_calls'] == int(Gz.call.sum())
                       and r['null_n'] >= 4 and r['tau_shrink'] == 'fixed' and np.isfinite(r['nested_pi1']))
            else:                 # other tiers (and confounded-tier units with nothing to report) output no per-gene calibrated table, let alone naive calls
                ok &= len(Gz) == 0 and r['n_calibrated_calls'] is None and (want_rep is None or r['report'] == want_rep)
            ok_all &= ok
            rho = '' if not np.isfinite(r['consistency_rho']) else f', rho {r["consistency_rho"]:.2f}'
            zz = f'z for {len(Gz)} genes, {int(Gz.call.sum())} calls' if len(Gz) else ('nothing reported' if r.get('report') == REPORT_NOTHING else 'no gene table')
            say(f'[{"PASS" if ok else "FAIL"}] calibrate: {name:42s} -> {r["tier"]:17s} (expected {want}); design {r["design"]}, '
                f'direct n_eff {r["n_eff_direct"]:.1f}{rho}; {zz}')
        # Donors spanning sources: warned and listed
        C, T = _synthetic_counts(rng, [('A', 'X', 10), ('A', 'normal', 10), ('B', 'normal', 10)] + healthy, src_sd=0.3)
        T.loc[T.index[-1], 'donor'] = T.donor.iloc[11]          # the last healthy sample (source H4) is the same person as one of A's healthy donors
        cp, tp = os.path.join(td, 'c.tsv'), os.path.join(td, 't.csv'); C.to_csv(cp, sep='\t'); T.to_csv(tp, index=False)
        rows, txt = _cli(['calibrate', cp, tp])
        from .graph import multi_source_donors
        md = multi_source_donors(pd.DataFrame(dict(donor=T.donor, disease=T.disease, src=T.source)), 'src')
        ok = list(md) == [T.donor.iloc[11]] and md[T.donor.iloc[11]] == ['A', 'H4'] and 'appear in more than one source' in txt and T.donor.iloc[11] in txt
        ok_all &= ok
        say(f'[{"PASS" if ok else "FAIL"}] calibrate: a donor in two sources is flagged and listed ({T.donor.iloc[11]} in {md.get(T.donor.iloc[11])})')
        # squeeze_var matches the stored reference values
        from .calibrate import squeeze_var
        from scipy import stats as _st
        gi = np.arange(1, 301); q = _st.norm.ppf((((gi * 0.6180339887498949) % 1.0) * 299 + 0.5) / 300)
        var_cases = [(0.05 * np.exp(2.0 * q), 2), (0.05 * np.exp(1.2 * q), 3), (0.04 * (1 + 0.01 * np.cos(gi)), 4)]
        bad = []
        for (v, df), ref in zip(var_cases, SQUEEZE_VAR_REF):
            post, d0, s0 = squeeze_var(v, df)
            got = (float(d0), float(s0), float(post[0]), float(post[17]), float(post[-1]), float(post.sum()))
            for x, y in zip(got, ref):
                if not ((np.isinf(x) and np.isinf(y)) or abs(x - y) <= 1e-12 * max(1.0, abs(y))): bad.append((df, x, y))
        ok = not bad; ok_all &= ok
        say(f'[{"PASS" if ok else "FAIL"}] squeezeVar (limma fitFDist) matches stored reference values: prior df '
            + ', '.join(f'{r[0]:.4g}' for r in SQUEEZE_VAR_REF) + ' on three synthetic variance sets' + (f'; mismatches {bad}' if bad else ''))
        # evaluate: synthetic data on log scale, B has 12 affected and 12 withheld healthy donors; 4 external sources with 8 healthy each
        G = 400; base = rng.normal(5, 1, G); dis = rng.normal(0, 0.4, G) * (rng.random(G) < 0.3)
        seff = {s: rng.normal(0, 0.5, G) for s in ('B', 'E1', 'E2', 'E3', 'E4')}
        rows, Lr = [], []
        for s, d, n in [('B', 'X', 12), ('B', 'normal', 12)] + [(s, 'normal', 8) for s in ('E1', 'E2', 'E3', 'E4')]:
            for _ in range(n):
                Lr.append(base + seff[s] + (dis if d == 'X' else 0) + rng.normal(0, 0.3, G))
                rows.append(dict(sample=f's{len(rows)}', donor=f'd{len(rows)}', disease=d, source=s, cell_type='T cell'))
        T = pd.DataFrame(rows); Lr = np.array(Lr); genes = [f'g{i}' for i in range(G)]
        oracle = Lr - np.array([seff[s] for s in T.source])                                   # subtract the true source effects
        # centring by source, learned from training data only (B's mean comes from affected donors only; withheld healthy donors pass through the same transform)
        train = ~((T.source == 'B') & (T.disease == 'normal')).values
        mu = {s: Lr[train & (T.source == s).values].mean(0) for s in T.source.unique()}
        centred = Lr - np.array([mu[s] for s in T.source])
        files = {}
        for nm, M in [('ref', Lr), ('oracle', oracle), ('centred', centred)]:
            files[nm] = os.path.join(td, f'{nm}.tsv'); pd.DataFrame(M.T, index=genes, columns=T['sample']).to_csv(files[nm], sep='\t')
        tp = os.path.join(td, 'ev.csv'); T.to_csv(tp, index=False)
        res, _ = _cli(['evaluate', files['ref'], tp, '--reference-normalized', '--evaluated-source', 'B', '--disease', 'X',
                       '--corrected', files['oracle'], files['centred'], '--labels', 'oracle', 'centring', '--n-boot', '200'])
        S = {s['mode']: s for s in res['summary']}
        o, c = S['oracle'], S['centring']
        ok = o['gain'] >= 0.1 and o['dS'] <= -0.2 and c['dS'] <= -0.2 and c['gain'] < 0.1; ok_all &= ok
        say(f'[{"PASS" if ok else "FAIL"}] evaluate: oracle correction  A {o["A_uncorrected"]:.2f} -> {o["A_corrected"]:.2f} (gain {o["gain"]:+.2f}), '
            f'S {o["S_uncorrected"]:.2f} -> {o["S_corrected"]:.2f}; centring  A -> {c["A_corrected"]:.2f} (gain {c["gain"]:+.2f}), '
            f'S -> {c["S_corrected"]:.2f}  (expected: oracle gains, centring removes the source and the disease with it)')
        T2 = T[~((T.source == 'B') & (T.disease == 'normal'))]; tp2 = os.path.join(td, 'ev2.csv'); T2.to_csv(tp2, index=False)
        res2, txt = _cli(['evaluate', files['ref'], tp2, '--reference-normalized', '--evaluated-source', 'B', '--disease', 'X',
                          '--corrected', files['oracle'], '--n-boot', '50'])
        ok = 'summary' not in res2 and 'CANNOT be scored' in txt; ok_all &= ok
        say(f'[{"PASS" if ok else "FAIL"}] evaluate: no withheld healthy donors -> reports that the disease recovery cannot be scored')
    # gate of correct (scvi not needed)
    from .correct import gate
    def obs(nA, ext_same):
        rows = [dict(_donor=f'a{i}', _dis='X', _src='B', assay='v3') for i in range(nA)]
        rows += [dict(_donor=f'h{i}', _dis='normal', _src='P', assay='v3') for i in range(ext_same)]
        rows += [dict(_donor=f'o{i}', _dis='normal', _src='Q', assay='v2') for i in range(20)]
        return pd.DataFrame(rows)
    ns = lambda **k: argparse.Namespace(evaluated_source='B', target='X', normal='normal', protocol_cols=['assay'], **k)
    t1 = gate(obs(20, 10), ns(same_protocol_sources=['P']))[0]
    t2, why2 = gate(obs(80, 10), ns(same_protocol_sources=None))
    t3 = gate(obs(80, 3), ns(same_protocol_sources=['P']))[0]
    t4 = gate(obs(80, 10), ns(same_protocol_sources=['P']))[0]
    ok = (not t1) and (not t2) and ('P (10 healthy donors)' in why2[-1]) and (not t3) and t4; ok_all &= ok
    say(f'[{"PASS" if ok else "FAIL"}] correct gate: 20 affected -> refuse; undeclared protocol -> refuse and suggest "P"; '
        f'3 same-protocol donors -> refuse; 80 affected + 10 declared -> run')
    # estimate: within-source estimate with the source as a covariate
    from .estimate import within_source_fit
    from scipy import stats as _st
    G = 300; des = [('A', 'X', 12), ('A', 'normal', 4), ('B', 'X', 3), ('B', 'normal', 15), ('C', 'X', 1), ('C', 'normal', 1), ('D', 'normal', 20), ('E', 'X', 9)]
    seff = {k: rng.normal(0, 1.0, G) for k in 'ABCDE'}; beta = rng.normal(0, 0.5, G); beta[:150] = 0; rows, Y = [], []
    for s_, d_, n_ in des:
        for i in range(n_):
            Y.append(seff[s_] + beta * (d_ == 'X') + rng.normal(0, 0.3, G)); rows.append(dict(donor=f'{s_}{d_}{i}', disease=d_, src=s_))
    Le = np.array(Y); me = pd.DataFrame(rows); fit = within_source_fit(Le, me, 'X', 'normal')
    keep = me.src.isin(['A', 'B', 'C']).values
    X = np.column_stack([(me.src[keep] == k).astype(float) for k in 'ABC'] + [(me.disease[keep] == 'X').astype(float)])
    coef = np.linalg.lstsq(X, Le[keep], rcond=None)[0]; res = Le[keep] - X @ coef; dfe = int(keep.sum()) - 4
    s2 = (res ** 2).sum(0) / dfe; se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[3, 3]); ne = design_graph({'A': {'X': 12, 'normal': 4}, 'B': {'X': 3, 'normal': 15}, 'C': {'X': 1, 'normal': 1}})['X']['neff_direct']
    fdr_w = int((fit['q'][:150] < 0.05).sum()); fdr_p = int((fit['pooled_q'][:150] < 0.05).sum())
    ok = (np.abs(fit['beta'] - coef[3]).max() < 1e-10 and np.abs(fit['se'] - se).max() < 1e-10 and fit['df'] == dfe and abs(4 * fit['sum_w'] - ne) < 1e-9
          and np.abs(fit['se'] - 2 * np.sqrt(s2 / ne)).max() < 1e-10 and [u[0] for u in fit['unused']] == ['D', 'E'] and fdr_w <= 8 and fdr_p >= 40)
    ok_all &= ok
    say(f'[{"PASS" if ok else "FAIL"}] estimate: equals least squares with source dummies (max diff {np.abs(fit["beta"] - coef[3]).max():.1e}); se = 2s/sqrt(n_eff), '
        f'n_eff {ne:.1f}; one-group sources unused; false calls among 150 null genes {fdr_w} with the source, {fdr_p} without')
    rows, Y = [], []
    for k in range(15):
        b_ = rng.normal(0, 1, G)
        for d_ in ('X', 'normal'): Y.append(b_ + beta * (d_ == 'X') + rng.normal(0, 0.3, G)); rows.append(dict(donor=f'b{k}{d_}', disease=d_, src=f'b{k}'))
    Lp = np.array(Y); fp = within_source_fit(Lp, pd.DataFrame(rows), 'X', 'normal'); tp = _st.ttest_1samp(Lp[0::2] - Lp[1::2], 0, axis=0).statistic
    ok = fp['df'] == 14 and np.abs(fp['t'] - tp).max() < 1e-8; ok_all &= ok
    say(f'[{"PASS" if ok else "FAIL"}] estimate: 15 sources of 1 v 1 give the paired t-test (df {fp["df"]}, max diff {np.abs(fp["t"] - tp).max():.1e})')
    # one grading path: two sources of 10 v 10 with opposite effects, and the same two with one shared effect
    from .calibrate import judge
    from .estimate import run as _erun
    for sign_, want in ((-1, (T_DESC, CONS_NOT)), (1, (T_INF, CONS_AGREE))):
        rg = np.random.default_rng(11); be_ = rg.normal(0, 0.5, G); rows, Y = [], []
        for s_, f_ in (('S1', 1), ('S2', sign_)):
            b_ = rg.normal(0, 0.5, G)
            for d_ in ('X', 'normal'):
                for i in range(10): Y.append(b_ + f_ * be_ * (d_ == 'X') + rg.normal(0, 0.3, G)); rows.append(dict(donor=f'{s_}{d_}{i}', disease=d_, src=s_, ct='c', tissue=''))
        Lg = np.array(Y); mg = pd.DataFrame(rows); jr = judge(mg, Lg, 'X', 'normal', 5)[0]; er = _erun(mg, Lg, np.arange(G).astype(str))[0][0]
        ok = all((r_['tier'], r_['consistency']) == want and r_['design_tier'] == T_INF for r_ in (jr, er)) and abs(jr['consistency_rho'] - er['consistency_rho']) < 1e-12; ok_all &= ok
        say(f'[{"PASS" if ok else "FAIL"}] one grading path: two sources of 10 v 10, {"opposite" if sign_ < 0 else "shared"} effects -> estimate {er["tier"]}, calibrate {jr["tier"]} (rho {er["consistency_rho"]:.2f})')
    # markers: comparisons between cell types within donors
    from .markers import unit_means, profiles, marker_fit, summarize as _msum, D_DONOR, D_SOURCE, D_ACROSS
    mk = {c: rng.normal(0, 1, G) for c in 'ABCD'}; mk['A'][:200] = mk['B'][:200]          # A and B do not differ in the first 200 genes
    rows, Y = [], []
    # A (the cluster) is held by the 8 donors of source S1 only; B (the reference) by every donor; C: donors without B in S2 and S3; D alone in S4
    for s_, n_, cts in (('S1', 8, 'AB'), ('S2', 20, 'BC'), ('S3', 20, 'B'), ('S3', 6, 'C'), ('S4', 5, 'D')):
        se_ = {'S1': rng.normal(0, 1.0, G)}.get(s_, seff.setdefault('m' + s_, rng.normal(0, 1.0, G)))
        for i in range(n_):
            de_ = rng.normal(0, 0.4, G)
            for c in cts: Y.append(mk[c] + se_ + de_ + rng.normal(0, 0.2, G)); rows.append(dict(donor=f'{s_}{cts}{i}', src=s_, ct=c))
    Lm = np.array(Y); mm_ = pd.DataFrame(rows); Yu, Um = unit_means(Lm, mm_)
    Tm, YA, YR = profiles(Yu, Um, 'A', ['B']); fm = marker_fit(Tm, YA, YR); sm = _msum(fm, 0.05)
    dA = Lm[(mm_.ct == 'A').values] - Lm[((mm_.ct == 'B') & (mm_.src == 'S1')).values]; tt = _st.ttest_1samp(dA, 0, axis=0)
    truth = set(np.argsort(-np.abs(mk['A'] - mk['B']))[:100]); top_w = set(np.argsort(-np.abs(fm['beta']))[:100]); top_u = set(np.argsort(-np.abs(fm['pooled_beta']))[:100])
    fc = int((fm['q'][:200] < 0.05).sum())
    ok = (fm['design'] == D_DONOR and fm['n_pairs'] == 8 and fm['n_reference'] == 48 and np.abs(fm['t'] - tt.statistic).max() < 1e-8
          and np.abs(fm['p'] - tt.pvalue).max() < 1e-10 and fc <= 10 and len(top_w & truth) >= 90 and len(top_u & truth) <= 70
          and sm['unpaired_differs'] and sm['unpaired_top_kept'] < sm['unpaired_top_kept_expected_lo'])
    ok_all &= ok
    say(f'[{"PASS" if ok else "FAIL"}] markers: within donors equals the paired t-test (max diff {np.abs(fm["t"] - tt.statistic).max():.1e}); cluster held by one source of four: '
        f'true top-100 markers recovered {len(top_w & truth)} within donors, {len(top_u & truth)} unpaired; unpaired keeps {sm["unpaired_top_kept"]:.0%} '
        f'(expected {sm["unpaired_top_kept_expected"]:.0%}), flagged; false calls among 200 null genes {fc}')
    Tc, YA, YR = profiles(Yu, Um, 'C', ['B']); fc_ = marker_fit(Tc, YA, YR)       # C with B in the 20 donors of S2 -> within donors
    Yu2 = Yu[~((Um.src == 'S2') & (Um.ct == 'B')).values]; Tc2, YA2, YR2 = profiles(Yu2, Um[~((Um.src == 'S2') & (Um.ct == 'B'))].reset_index(drop=True), 'C', ['B'])
    fs = marker_fit(Tc2, YA2, YR2)                                                 # B removed from S2: no donor holds C and B; S3 holds 6 donors with C and 20 with B
    Td, YA3, YR3 = profiles(Yu, Um, 'D', ['B']); fd = marker_fit(Td, YA3, YR3)
    ok = (fc_['design'] == D_DONOR and fc_['n_pairs'] == 20 and fs['design'] == D_SOURCE and fs['n_pairs'] == 0 and list(fs['n_by_source'].items()) == [('S3', (6, 20))]
          and abs(fs['n_eff'] - 4 / (1 / 6 + 1 / 20)) < 1e-9 and np.corrcoef(fs['beta'], mk['C'] - mk['B'])[0, 1] > 0.95 and fd['design'] == D_ACROSS and 'beta' not in fd)
    ok_all &= ok
    say(f'[{"PASS" if ok else "FAIL"}] markers designs: 20 donors hold both -> within donors; none, but one source holds 6 v 20 donors -> within sources '
        f'(n_eff {fs["n_eff"]:.1f}); cluster alone in its source -> across sources, no estimate')
    say('selftest ' + ('PASSED' if ok_all else 'FAILED'))
    return bool(ok_all)
