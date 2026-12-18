"""Disease–source bipartite design graph: connectivity, effective sample size n_eff = 4/R_eff, three tiers (or not graded), leave-one-donor-out connectivity check.
The graph uses donor counts as edge conductances.
Here n_eff = 4/R_eff, the GWAS N_eff scale: a single source with n₁ affected + n₀ healthy gives n_eff = 4(1/n₁ + 1/n₀)⁻¹ (5v5 → 10, 20v20 → 40).

Design tiers, set by the donor table of one tissue and cell type; final_tier() then moves adequate to limited where the sources were not shown to agree:
  adequate           direct-edge n_eff ≥ 40. Direct edge = one source with ≥1 donor on each side; under the additive model the source effect cancels
                     by subtraction within the source, so many small batches each holding affected and healthy donors form a block design,
                     and ≥5 donors per batch are not needed.
                     It also needs the sources to be shown to agree (between-source consistency ρ > 0.5, computed by calibrate where ≥2 sources hold
                     ≥5 donors on each side and both ceilings exceed 0.2) or, where agreement cannot be tested, one source reaching 40 by itself; otherwise the contrast is limited.
  limited            direct edges, but direct n_eff < 40.
  confounded         no direct edge: connected only through other diseases, or disconnected. Read as a calibrated statistic against the sham-contrast null;
                     nothing is reported when fewer than 3 qualifying healthy sources lie outside the disease's sources, or fewer than 5 affected donors exist.
  not graded         no tier (a check made before grading): the batch column was declared a clinical grouping (--batch-is-clinical). A column in which each level holds
                     a single disease label (it refines the disease label) only triggers a warning."""
import numpy as np

from .data import is_blank

NEFF_INFER = 40.0          # direct-edge n_eff at or above this value: adequate tier (the screening line of the paper's Box 1)
MIN_DONORS = 5             # minimum donors per side for the consistency test (ρ) and for the healthy sources of the null
RHO_REJECT = 0.5           # between-source consistency ρ ≤ 0.5: additivity rejected, adequate moves to limited

T_INF = 'adequate'
T_DESC = 'limited'
T_CAL = 'confounded'
T_UNREAD = 'not graded'
TIERS = (T_INF, T_DESC, T_CAL, T_UNREAD)

# Connection type (a detail column, not a tier)
CONN_DIRECT = 'direct'             # has a direct edge
CONN_INDIRECT = 'indirect only'    # connected only through other diseases
CONN_NONE = 'disconnected'         # not connected to healthy donors, n_eff = 0


def _components(n, edges):
    """edges: [(i, j)]; returns the connected-component label of each node."""
    import scipy.sparse as sp, scipy.sparse.csgraph as cg
    if not edges: return np.arange(n)
    i, j = np.array(edges).T
    A = sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    return cg.connected_components(A, directed=False)[1]


def design_graph(tab, target='normal', loo=True):
    """tab: {source: {disease: n_donor}}.
    Two-factor fixed effects y = β_disease + γ_source + ε: differences of disease effects are identifiable only within a connected component;
    Var(β_d − β_h) = σ²·R_eff, where R_eff is the graph resistance distance with donor counts as conductances (Laplacian pseudoinverse); n_eff = 4/R_eff.
    Returns {disease: dict(connected, neff_graph, neff_direct, degree, loo_connected)}:
      neff_direct counts only direct edges (sources holding both the disease and healthy donors), also multiplied by 4;
      loo_connected = whether the disease stays connected after removing any single donor; None for disconnected diseases.
    Leave-one-donor-out works on edges: only an edge with a donor count of 1 disappears when one donor is removed (a donor spanning two diseases
    counts as two separate edges)."""
    srcs = list(tab); dis = sorted({d for s in srcs for d in tab[s] if tab[s][d] > 0})
    out = {d: dict(connected=False, neff_graph=0.0, neff_direct=0.0,
                   degree=sum(1 for s in srcs if tab[s].get(d, 0) > 0), loo_connected=None)
           for d in dis if d != target}
    if target not in dis: return out
    nodes = ['S:' + str(s) for s in srcs] + ['D:' + d for d in dis]; idx = {x: i for i, x in enumerate(nodes)}
    n = len(nodes); Lap = np.zeros((n, n)); edges, w1 = [], []
    for s in srcs:
        for d, w in tab[s].items():
            if w <= 0: continue
            i, j = idx['S:' + str(s)], idx['D:' + d]; w = float(w)
            Lap[i, i] += w; Lap[j, j] += w; Lap[i, j] -= w; Lap[j, i] -= w
            edges.append((i, j))
            if w == 1: w1.append(len(edges) - 1)
    Lp = np.linalg.pinv(Lap, rcond=1e-12)
    comp = _components(n, edges); t = idx['D:' + target]
    fragile = set()
    if loo:   # remove each weight-1 edge in turn and record which diseases lose their connection to the healthy node
        for e in w1:
            c2 = _components(n, edges[:e] + edges[e + 1:])
            for d in out:
                a = idx['D:' + d]
                if comp[a] == comp[t] and c2[a] != c2[t]: fragile.add(d)
    for d in out:
        a = idx['D:' + d]
        out[d]['neff_direct'] = float(4 * sum((1 / tab[s][d] + 1 / tab[s][target]) ** -1
                                              for s in srcs if tab[s].get(d, 0) > 0 and tab[s].get(target, 0) > 0))
        if comp[a] == comp[t]:
            R = Lp[a, a] + Lp[t, t] - 2 * Lp[a, t]
            out[d].update(connected=True, neff_graph=float(4 / R) if R > 0 else float('inf'),
                          loo_connected=(d not in fragile) if loo else None)
    return out


def crossed_sources(tab, d, target='normal', min_donors=MIN_DONORS):
    """Sources with ≥ min_donors donors on both the disease and the healthy side (min_donors=1 gives the sources holding direct edges)."""
    return [s for s in tab if tab[s].get(d, 0) >= min_donors and tab[s].get(target, 0) >= min_donors]


def connection_of(g):
    if not g['connected']: return CONN_NONE
    return CONN_DIRECT if g['neff_direct'] > 0 else CONN_INDIRECT


def tier_of(g, unreadable=False):
    """The three tiers, or not graded, by design alone (without the ρ downgrade; ρ needs expression data and is handled by calibrate)."""
    if unreadable: return T_UNREAD
    if g['neff_direct'] >= NEFF_INFER: return T_INF
    if g['neff_direct'] > 0: return T_DESC
    return T_CAL


def refines_disease(df, col, disease='disease', target='normal'):
    """Whether the batch column refines the disease label: each level of the column holds a single disease label (healthy included), and healthy donors exist.
    Such a column may be a clinical grouping (the Source column of the paper's COVID blood atlas), or a nested design in which each laboratory
    contributes only one disease; the table cannot tell them apart, so only a warning is given and the user declares it with --batch-is-clinical.
    Does not apply when there are no healthy donors (that case is disconnection)."""
    if target not in set(df[disease]): return False
    return bool((df.groupby(col)[disease].nunique() == 1).all())


def multi_source_donors(df, col, donor='donor', disease='disease'):
    """Donor IDs that appear in two or more sources: {donor: [sources]}. Disease labels are not compared (the `disease` argument is unused); rows with a blank source or donor ID are ignored.
    The additive model assumes one source per donor; donors spanning sources (e.g. pooled or multiplexed samples processed in several batches) bias the direct-edge n_eff."""
    d = df[~(is_blank(df[col]) | is_blank(df[donor])).values]   # a blank label is not a source
    if not len(d): return {}
    g = d[col].astype(str).groupby(np.asarray(d[donor].astype(str), dtype=object)).agg(lambda x: sorted(set(x)))   # by donor ID only
    out = {}
    for dn, v in g.items():
        if len(v) > 1: out[str(dn)] = list(v)
    return out


def neff_reading(neff):
    """Short reading of a direct-edge n_eff: no direct contrast, limited or adequate."""
    if neff <= 0: return 'no direct contrast'
    return 'adequate' if neff >= NEFF_INFER else 'limited'


# Consistency status of the sources of one unit (a field of its own, next to the design tier and the final tier)
CONS_AGREE = 'agree'                    # rho above RHO_REJECT
CONS_NOT = 'not shown to agree'         # rho at or below RHO_REJECT
CONS_UNTESTABLE = 'not testable'        # several sources, but no pair with enough donors or ceilings
CONS_ONE = 'one source'                 # a single source holds both groups
CONS_OFF = 'not tested'                 # the test was switched off, or only a donor table was given
CONS_NA = ''                            # no source holds both groups


def single_source_neff(tab, dis, normal='normal'):
    """Largest n_eff of one source alone, 4(1/n_affected + 1/n_healthy)^-1, over the sources that hold both groups (0 if none)."""
    v = [4.0 / (1.0 / c[dis] + 1.0 / c[normal]) for c in tab.values() if c.get(dis, 0) > 0 and c.get(normal, 0) > 0]
    return float(max(v)) if v else 0.0


def final_tier(design_tier, consistency, single=None):
    """The one rule that turns the design tier and the consistency status into the tier that is reported. Used by `estimate` and `calibrate`.
    Adequate needs direct-edge n_eff >= 40 and either sources shown to agree (rho > RHO_REJECT; one source holding both groups counts as agreeing
    with itself) or, where agreement cannot be tested or the test was switched off (CONS_UNTESTABLE, CONS_OFF), one source reaching NEFF_INFER
    by itself (single = its n_eff). Sources not shown to agree (CONS_NOT) give limited even if one source reaches it. Otherwise the contrast is limited."""
    if design_tier != T_INF or consistency in (CONS_AGREE, CONS_ONE): return design_tier
    if consistency == CONS_NOT: return T_DESC
    return T_INF if single is not None and single >= NEFF_INFER else T_DESC


def donor_tab(df, src='src', disease='disease', donor='donor'):
    """Sample/donor table → {source: {disease: donor count}} (donors deduplicated)."""
    tab = {}
    for (s, d), k in df.groupby([src, disease])[donor].nunique().items():
        if k > 0: tab.setdefault(str(s), {})[str(d)] = int(k)
    return tab
