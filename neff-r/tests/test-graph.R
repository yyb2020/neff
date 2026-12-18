# Reference values computed with the Python package neff (neff/graph.py: design_graph) on random designs.
# Each case checks connectivity, graph and direct-edge n_eff, degree and the leave-one-donor-out check.

library(neffr)
tol <- 1e-8
chk <- function(tab, exp) {
  g <- design_graph(tab, "normal")
  g <- g[match(exp$disease, g$disease), ]
  stopifnot(identical(g$connected, exp$connected), identical(as.integer(g$degree), as.integer(exp$degree)))
  stopifnot(all(abs(g$neff_direct - exp$neff_direct) < tol * pmax(1, exp$neff_direct)))
  fin <- is.finite(exp$neff_graph)
  stopifnot(all(abs(g$neff_graph[fin] - exp$neff_graph[fin]) < 1e-6 * pmax(1, exp$neff_graph[fin])), all(!is.finite(g$neff_graph[!fin])))
  stopifnot(identical(g$loo_connected, exp$loo_connected))
}

chk(matrix(c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 13, 0, 3, 0, 0, 0, 1, 13, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 3), nrow = 7, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(FALSE, FALSE, FALSE, FALSE), neff_graph = c(0.0, 0.0, 0.0, 0.0), neff_direct = c(0.0, 0.0, 0.0, 0.0), degree = c(1, 3, 1, 2), loo_connected = c(NA, NA, NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(13, 0, 0, 30, 0, 0, 30, 1, 13, 13), nrow = 2, dimnames = list(c("s0", "s1"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D3", "D4"), connected = c(TRUE, TRUE, TRUE), neff_graph = c(16.382317584885115, 36.58966565349548, 26.87053571428571), neff_direct = c(0.0, 36.27906976744186, 26.0), degree = c(1, 2, 2), loo_connected = c(TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 1, 0, 2, 13, 8, 0, 0, 13, 1, 0, 30, 1, 8, 8, 1, 8, 5, 1, 30, 0, 2, 1, 0, 0, 30, 0, 0, 13, 0, 3, 8, 0, 1, 0, 0, 0, 0, 0, 1), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(TRUE, TRUE, TRUE, TRUE), neff_graph = c(41.147133521481095, 36.95086584343932, 43.53665469182423, 6.521017034202033), neff_direct = c(29.214285714285715, 17.233333333333334, 29.870967741935484, 2.0), degree = c(7, 6, 4, 2), loo_connected = c(TRUE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 1, 3, 0, 30, 13), nrow = 2, dimnames = list(c("s0", "s1"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D1", "D2", "D3"), connected = c(FALSE, FALSE, FALSE), neff_graph = c(0.0, 0.0, 0.0), neff_direct = c(0.0, 0.0, 0.0), degree = c(1, 1, 2), loo_connected = c(NA, NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 13, 0, 0, 1, 0, 0, 3, 5, 0), nrow = 5, dimnames = list(c("s0", "s1", "s2", "s3", "s4"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D2", "D3"), connected = c(FALSE, FALSE), neff_graph = c(0.0, 0.0), neff_direct = c(0.0, 0.0), degree = c(2, 2), loo_connected = c(NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(2, 30, 0, 0, 30, 0, 0, 0, 13, 5, 0, 0, 0, 5, 0, 0), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(TRUE), neff_graph = c(24.07619047619046), neff_direct = c(24.076190476190476), degree = c(3), loo_connected = c(TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 1, 0, 1, 0, 0, 2, 8, 1, 30, 0, 30), nrow = 6, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(TRUE), neff_graph = c(7.426523297491016), neff_direct = c(7.426523297491039), degree = c(5), loo_connected = c(TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 0, 0, 13, 13, 8, 0, 5, 1, 1, 0, 30, 1, 0, 0, 30, 2, 0, 0, 5, 0, 2, 0, 8, 0, 8, 8, 1), nrow = 5, dimnames = list(c("s0", "s1", "s2", "s3", "s4"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D1", "D2", "D3", "D4", "D5"), connected = c(FALSE, FALSE, FALSE, FALSE, FALSE), neff_graph = c(0.0, 0.0, 0.0, 0.0, 0.0), neff_direct = c(0.0, 0.0, 0.0, 0.0, 0.0), degree = c(4, 4, 2, 2, 4), loo_connected = c(NA, NA, NA, NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(0, 8, 0, 3, 0, 0, 5, 5, 0, 0, 0, 2, 3, 0, 2, 2, 1, 5, 1, 0, 0, 0, 30, 2, 0, 0, 1, 0, 8, 1), nrow = 6, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(TRUE, TRUE, TRUE, TRUE), neff_graph = c(15.889627115581435, 11.37482107539044, 7.785439743025016, 7.107026109004523), neff_direct = c(12.307692307692307, 4.800000000000001, 0.0, 0.0), degree = c(3, 5, 3, 3), loo_connected = c(TRUE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 1, 13, 1, 0, 0, 0, 0, 0, 0, 0, 0, 30, 3, 0), nrow = 3, dimnames = list(c("s0", "s1", "s2"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D4"), connected = c(TRUE, TRUE), neff_graph = c(1.6901408450704247, 3.0000000000000067), neff_direct = c(0.0, 3.0), degree = c(1, 2), loo_connected = c(FALSE, FALSE), stringsAsFactors = FALSE))
chk(matrix(c(0, 13, 0, 8, 0, 0), nrow = 2, dimnames = list(c("s0", "s1"), c("normal", "D1", "D2"))),
    data.frame(disease = c("D1"), connected = c(TRUE), neff_graph = c(19.809523809523803), neff_direct = c(19.80952380952381), degree = c(1), loo_connected = c(TRUE), stringsAsFactors = FALSE))
chk(matrix(c(2, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1), nrow = 2, dimnames = list(c("s0", "s1"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D5"), connected = c(TRUE), neff_graph = c(3.3333333333333335), neff_direct = c(3.3333333333333335), degree = c(1), loo_connected = c(FALSE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 0, 0, 0, 0, 0, 0, 13, 0, 0, 5, 0, 1, 0, 1, 1, 0, 3, 0, 1, 0, 0, 0, 3, 5, 1, 8, 0, 0, 3), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D1", "D2", "D3"), connected = c(FALSE, FALSE, FALSE), neff_graph = c(0.0, 0.0, 0.0), neff_direct = c(0.0, 0.0, 0.0), degree = c(3, 4, 5), loo_connected = c(NA, NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(2, 0, 13, 30, 8, 0, 3, 0, 0, 8, 0, 5, 0, 1, 3, 3, 0, 0, 0, 0, 13, 13, 0, 0, 30, 3, 0, 1, 0, 0, 3, 0, 0, 0, 0, 0, 8, 2, 1, 30, 0, 1, 2, 0, 8, 0, 0, 0), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D1", "D2", "D3", "D4", "D5"), connected = c(TRUE, TRUE, TRUE, TRUE, TRUE), neff_graph = c(37.988893835049865, 28.581408078453645, 24.875238011888108, 29.67079110845371, 27.686152882520396), neff_direct = c(23.142857142857142, 19.80952380952381, 17.370967741935484, 19.0, 22.933333333333334), degree = c(5, 2, 4, 4, 3), loo_connected = c(TRUE, TRUE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 0, 0, 0, 0, 0, 2, 13, 5, 0, 0, 0, 0, 3), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(FALSE), neff_graph = c(0.0), neff_direct = c(0.0), degree = c(4), loo_connected = c(NA), stringsAsFactors = FALSE))
chk(matrix(c(8, 30, 0, 1, 0, 8, 13, 0, 0, 30, 8, 8, 1, 0, 0, 8, 13, 0, 0, 0, 0, 13, 1, 2, 0, 0, 0, 8, 0, 0, 0, 8, 0, 0, 0, 2, 0, 3, 30, 0, 30, 2, 0, 0, 1, 0, 8, 3), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D1", "D2", "D3", "D4", "D5"), connected = c(TRUE, TRUE, TRUE, TRUE, TRUE), neff_graph = c(79.7988116497006, 56.95563034296957, 29.87867308857646, 59.16972386001602, 69.77740461138659), neff_direct = c(63.55555555555556, 43.333333333333336, 3.5555555555555554, 47.67300916138126, 52.57268170426065), degree = c(5, 4, 2, 3, 5), loo_connected = c(TRUE, TRUE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 3, 0, 3, 0, 1, 1, 0, 0, 1, 3, 3, 13, 2, 0), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(TRUE), neff_graph = c(11.666666666666671), neff_direct = c(11.666666666666666), degree = c(5), loo_connected = c(TRUE), stringsAsFactors = FALSE))
chk(matrix(c(8, 0, 0, 0, 0, 0, 3, 3, 0, 0), nrow = 5, dimnames = list(c("s0", "s1", "s2", "s3", "s4"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(FALSE), neff_graph = c(0.0), neff_direct = c(0.0), degree = c(2), loo_connected = c(NA), stringsAsFactors = FALSE))
chk(matrix(c(3, 30, 2, 1, 3, 5, 1, 30, 0, 13, 1, 13, 1, 0, 0, 0, 0, 13, 5, 0), nrow = 4, dimnames = list(c("s0", "s1", "s2", "s3"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(TRUE, TRUE, TRUE, TRUE), neff_graph = c(42.62430528834777, 50.66033915216852, 3.360984546451707, 43.92700608035269), neff_direct = c(29.68049155145929, 42.66002214839424, 3.0, 41.993355481727576), degree = c(4, 3, 1, 2), loo_connected = c(TRUE, TRUE, FALSE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(8, 1, 0, 2, 30, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 30, 0, 1, 0, 2, 0, 0, 0, 0, 5, 0, 3, 1, 0, 8), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D1", "D2", "D3"), connected = c(TRUE, TRUE, TRUE), neff_graph = c(3.8728816623875284, 15.080491551459323, 13.12004276502622), neff_direct = c(3.8709677419354835, 12.93763440860215, 10.90909090909091), degree = c(1, 4, 4), loo_connected = c(FALSE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 1, 0, 1, 2, 0, 0, 1, 0, 1), nrow = 2, dimnames = list(c("s0", "s1"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(TRUE, FALSE, TRUE, TRUE), neff_graph = c(1.9999999999999996, 0.0, 2.0, 1.9999999999999996), neff_direct = c(2.0, 0.0, 2.0, 2.0), degree = c(1, 1, 1, 1), loo_connected = c(FALSE, NA, FALSE, FALSE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 1, 13, 0, 0, 0, 1, 0, 3, 0, 0, 0, 0, 1, 0, 3), nrow = 7, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D1", "D2", "D3"), connected = c(FALSE, FALSE, FALSE), neff_graph = c(0.0, 0.0, 0.0), neff_direct = c(0.0, 0.0, 0.0), degree = c(2, 3, 2), loo_connected = c(NA, NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(1, 30, 0, 5, 3, 0, 0, 5, 2, 0, 0, 13, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 5, 0, 8, 0, 2, 30, 13, 0, 3, 0, 0, 0, 2, 0, 0, 2, 0, 0), nrow = 7, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D1", "D2", "D3", "D4", "D5"), connected = c(TRUE, FALSE, TRUE, TRUE, TRUE), neff_graph = c(30.39682840493895, 0.0, 13.355863847974645, 69.70178200250402, 13.537507480956753), neff_direct = c(20.583333333333332, 0.0, 12.0, 68.66666666666667, 12.3), degree = c(3, 1, 3, 4, 2), loo_connected = c(TRUE, NA, TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 30, 30, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 5, 8, 1, 0, 8, 0), nrow = 7, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D1", "D2", "D3"), connected = c(TRUE, TRUE, TRUE), neff_graph = c(2.553191489361725, 2.681564245810075, 3.8709677419355186), neff_direct = c(0.0, 0.0, 3.8709677419354835), degree = c(1, 1, 5), loo_connected = c(FALSE, FALSE, FALSE), stringsAsFactors = FALSE))
chk(matrix(c(0, 30, 0, 1, 5, 1, 1, 0, 5, 30, 1, 0, 13, 0, 0, 0, 0, 0, 0, 13, 13, 0, 2, 0), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1", "D2"))),
    data.frame(disease = c("D1", "D2"), connected = c(TRUE, TRUE), neff_graph = c(77.19210415791667, 31.3022685469037), neff_direct = c(74.44444444444444, 20.825396825396822), degree = c(4, 3), loo_connected = c(TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 5, 8, 0, 0, 2, 0, 0, 1, 3), nrow = 5, dimnames = list(c("s0", "s1", "s2", "s3", "s4"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(FALSE), neff_graph = c(0.0), neff_direct = c(0.0), degree = c(3), loo_connected = c(NA), stringsAsFactors = FALSE))
chk(matrix(c(0, 5, 3, 0, 30, 0, 8, 0, 3, 0, 0, 0, 0, 30, 0, 0, 0, 8, 0, 0, 8, 1, 0, 0, 0, 0, 2, 0, 1, 1, 0, 0, 1, 0, 0, 1, 0, 30, 13, 30, 0, 0), nrow = 7, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D1", "D2", "D3", "D4", "D5"), connected = c(TRUE, TRUE, TRUE, TRUE, TRUE), neff_graph = c(39.054129552628005, 33.08942164940062, 2.4513261562085105, 9.227570594278678, 81.31059403149679), neff_direct = c(32.76315789473684, 16.0, 0.0, 7.204301075268817, 70.9090909090909), degree = c(2, 2, 2, 3, 4), loo_connected = c(TRUE, TRUE, FALSE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 30, 0, 1, 0, 0, 8, 0), nrow = 4, dimnames = list(c("s0", "s1", "s2", "s3"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(FALSE), neff_graph = c(0.0), neff_direct = c(0.0), degree = c(1), loo_connected = c(NA), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 0, 0, 0, 0, 3, 0, 1, 1, 0, 13, 0, 8, 0, 8, 13, 0, 0, 30, 0, 3, 13), nrow = 6, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D1", "D2", "D3"), connected = c(FALSE, FALSE, FALSE), neff_graph = c(0.0, 0.0, 0.0), neff_direct = c(0.0, 0.0, 0.0), degree = c(3, 4, 3), loo_connected = c(NA, NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(0, 1, 2, 0, 0, 30, 0, 0, 8, 0, 13, 8, 1, 0, 8, 2, 30, 0, 0, 0), nrow = 4, dimnames = list(c("s0", "s1", "s2", "s3"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(TRUE, TRUE, TRUE, TRUE), neff_graph = c(3.87096774193549, 7.053159478435291, 6.676477569427945, 5.699234104631833), neff_direct = c(3.8709677419354835, 6.933333333333334, 6.4, 0.0), degree = c(1, 3, 3, 1), loo_connected = c(FALSE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 1, 0, 0, 5, 5, 0, 2, 5, 1, 0, 0, 3, 1, 0, 3, 0, 0, 0, 0, 1, 0, 0, 30, 3, 0, 0, 0, 30, 30, 0, 0, 0, 5, 0, 0, 0, 13, 5, 5, 1, 0, 1, 0, 8, 0, 0, 0), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D1", "D2", "D3", "D4", "D5"), connected = c(TRUE, TRUE, TRUE, TRUE, TRUE), neff_graph = c(22.37384318124478, 21.457649652288982, 41.03007796739623, 30.671041242605703, 19.442915799268512), neff_direct = c(17.633333333333333, 10.833333333333334, 34.285714285714285, 23.49206349206349, 12.307692307692307), degree = c(5, 2, 3, 4, 3), loo_connected = c(TRUE, TRUE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(30, 0, 0, 0, 0, 0, 30, 5, 0, 8, 0, 0, 0, 0, 5, 8, 5, 30, 0, 30), nrow = 5, dimnames = list(c("s0", "s1", "s2", "s3", "s4"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D1", "D2", "D3"), connected = c(TRUE, TRUE, TRUE), neff_graph = c(17.737961926091796, 10.319218241042348, 25.263157894736818), neff_direct = c(0.0, 0.0, 25.263157894736842), degree = c(3, 1, 4), loo_connected = c(TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 5, 0, 13, 1, 0, 1, 0, 0, 0, 13, 0, 0, 5, 0, 0, 0, 1, 0, 0, 0, 3, 0), nrow = 4, dimnames = list(c("s0", "s1", "s2", "s3"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D1", "D2", "D3", "D4", "D5"), connected = c(FALSE, FALSE, TRUE, TRUE, TRUE), neff_graph = c(0.0, 0.0, 9.999999999999998, 3.333333333333331, 7.500000000000004), neff_direct = c(0.0, 0.0, 10.0, 3.3333333333333335, 7.5), degree = c(3, 1, 1, 1, 1), loo_connected = c(NA, NA, TRUE, FALSE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(30, 0, 0, 0, 0, 2, 0, 1, 0, 0, 8, 0, 0, 0, 30, 0, 13, 0, 0, 1, 0, 0, 3, 0), nrow = 4, dimnames = list(c("s0", "s1", "s2", "s3"), c("normal", "D1", "D2", "D3", "D4", "D5"))),
    data.frame(disease = c("D1", "D2", "D3", "D4", "D5"), connected = c(TRUE, FALSE, FALSE, TRUE, FALSE), neff_graph = c(1.8955042527339008, 0.0, 0.0, 36.279069767441804, 0.0), neff_direct = c(0.0, 0.0, 0.0, 36.27906976744186, 0.0), degree = c(2, 1, 1, 2, 1), loo_connected = c(FALSE, NA, NA, TRUE, NA), stringsAsFactors = FALSE))
chk(matrix(c(8, 0, 0, 0, 0, 0, 0, 2, 2, 0, 30, 0, 1, 0, 0, 13, 8, 8, 1, 0), nrow = 4, dimnames = list(c("s0", "s1", "s2", "s3"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(TRUE, TRUE, TRUE, TRUE), neff_graph = c(2.3502824858757014, 8.434437086092712, 3.555555555555549, 16.626631853785884), neff_direct = c(0.0, 6.4, 3.5555555555555554, 16.0), degree = c(1, 2, 2, 3), loo_connected = c(FALSE, TRUE, FALSE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 0, 0, 0, 1, 0, 13, 1, 30, 0), nrow = 6, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(FALSE), neff_graph = c(0.0), neff_direct = c(0.0), degree = c(4), loo_connected = c(NA), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 30, 13, 1, 0, 1, 1, 0, 3, 0, 0, 0, 2, 0, 0, 0, 1, 0, 5, 13, 1, 1, 0, 0, 0, 0, 8, 8, 5, 13, 0, 30, 0, 0, 0, 0, 0, 2), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(TRUE, TRUE, TRUE, TRUE), neff_graph = c(7.090767699812591, 25.471903370639346, 30.07468096408205, 5.896205229181182), neff_direct = c(0.0, 20.158730158730158, 27.07936507936508, 2.6666666666666665), degree = c(3, 5, 4, 2), loo_connected = c(TRUE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 0, 0, 8, 8, 1, 13, 0, 0, 30, 0), nrow = 3, dimnames = list(c("s0", "s1", "s2"), c("normal", "D1", "D2", "D3"))),
    data.frame(disease = c("D1", "D2", "D3"), connected = c(FALSE, FALSE, FALSE), neff_graph = c(0.0, 0.0, 0.0), neff_direct = c(0.0, 0.0, 0.0), degree = c(2, 2, 1), loo_connected = c(NA, NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(0, 0, 3, 0, 5, 0, 5, 30, 0, 1), nrow = 2, dimnames = list(c("s0", "s1"), c("normal", "D1", "D2", "D3", "D4"))),
    data.frame(disease = c("D1", "D2", "D3", "D4"), connected = c(FALSE, FALSE, FALSE, FALSE), neff_graph = c(0.0, 0.0, 0.0, 0.0), neff_direct = c(0.0, 0.0, 0.0, 0.0), degree = c(1, 1, 2, 1), loo_connected = c(NA, NA, NA, NA), stringsAsFactors = FALSE))
chk(matrix(c(8, 0, 8, 5, 0, 0, 0, 0, 0, 0, 0, 30, 0, 0, 0, 13), nrow = 8, dimnames = list(c("s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7"), c("normal", "D1"))),
    data.frame(disease = c("D1"), connected = c(TRUE), neff_graph = c(17.142857142857135), neff_direct = c(17.142857142857142), degree = c(2), loo_connected = c(TRUE), stringsAsFactors = FALSE))

# Worked examples from the paper: five affected and five healthy donors in one source give n_eff = 10;
# 20 and 20 give 40, the screening line; a disease with no healthy donors in its sources is "confounded".
g <- design_graph(matrix(c(5, 5), 1, dimnames = list("s1", c("D", "normal"))))
stopifnot(abs(g$neff_graph - 10) < 1e-9, abs(g$neff_direct - 10) < 1e-9, tier_of(g$neff_direct) == "limited")
g <- design_graph(matrix(c(20, 20), 1, dimnames = list("s1", c("D", "normal"))))
stopifnot(abs(g$neff_direct - 40) < 1e-9, tier_of(g$neff_direct) == "adequate")
g <- design_graph(matrix(c(10, 0, 4, 6, 0, 8), 2, dimnames = list(c("s1", "s2"), c("A", "B", "normal"))))
stopifnot(g$connected[g$disease == "A"], g$neff_direct[g$disease == "A"] == 0, tier_of(0) == "confounded")
stopifnot(tier_of(100, unreadable = TRUE) == "not graded")

# neff_check on a donor-level table: one row per cell is reduced to one row per donor.
cells <- data.frame(donor = rep(c(paste0("p", 1:6), paste0("h", 1:6)), each = 3),
                    disease = rep(c(rep("D", 6), rep("normal", 6)), each = 3),
                    study = rep(c("A", "A", "A", "B", "B", "B", "A", "A", "A", "B", "B", "B"), each = 3))
r <- neff_check(cells, source = "study")
stopifnot(nrow(r) == 1, r$n_donor == 6, abs(r$neff_direct - 12) < 1e-9, r$tier == "limited", r$n_direct_sources == 2)
# design_graph() addresses rows by position, so an empty row name does not break it (neff_check() drops such rows beforehand).
g <- design_graph(matrix(c(3, 2, 0, 0, 1, 5, 4, 0, 6), 3, dimnames = list(c("", "b", "c"), c("D", "E", "normal"))))
stopifnot(abs(g$neff_direct[g$disease == "D"] - 6.857142857142858) < 1e-9, abs(g$neff_graph[g$disease == "D"] - 9.000000000000004) < 1e-8, abs(g$neff_graph[g$disease == "E"] - 12.829090909090905) < 1e-8, identical(g$loo_connected, c(TRUE, TRUE)))
# neff_units: one graph per cell type; cells below min_cells do not count, and a donor listed as both counts as affected.
long <- rbind(cbind(cells, ct = "T"), cbind(cells[cells$study == "A", ], ct = "B"), data.frame(donor = "p1", disease = "normal", study = "A", ct = "T")[rep(1, 3), ])
u <- neff_units(long, source = "study", cell_type = "ct", min_cells = 3)
stopifnot(identical(u$cell_type, c("B", "T")), all(abs(u$neff_direct - c(6, 12)) < 1e-9), identical(u$enough_donors, c(FALSE, TRUE)), all(u$design_tier == "limited"))
stopifnot(nrow(neff_units(long, source = "study", cell_type = "ct", min_cells = 4)) == 0)
cat("neffr tests passed:", 40, "random designs\n")
