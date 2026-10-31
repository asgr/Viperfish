ns = asNamespace("Viperfish")
get_const = function(x) get(x, envir = ns)

test_that("forward/inverse unit constants are consistent", {
  pairs = list(
    c(".c_to_mps", ".mps_to_c"),
    c(".lsol_to_erg", ".erg_to_lsol"),
    c(".pc_to_m", ".m_to_pc"),
    c(".kpc_to_m", ".m_to_kpc"),
    c(".mpc_to_m", ".m_to_mpc"),
    c(".mpc_to_cm", ".cm_to_mpc"),
    c(".msol_to_kg", ".kg_to_msol"),
    c(".lsol_to_w", ".w_to_lsol"),
    c(".jansky_to_cgs", ".cgs_to_jansky"),
    c(".jansky_to_si", ".si_to_jansky"),
    c(".cgs_to_si", ".si_to_cgs")
  )
  for (p in pairs) {
    expect_equal(get_const(p[1]) * get_const(p[2]), 1, tolerance = 1e-5, info = paste(p, collapse = " / "))
  }
})

test_that("distance and energy constants are mutually consistent", {
  expect_equal(get_const(".kpc_to_m") * 1e3, get_const(".mpc_to_m"))
  expect_equal(get_const(".mpc_to_cm"), get_const(".mpc_to_m") * 100)
  expect_equal(get_const(".lsol_to_erg"), get_const(".lsol_to_w") * 1e7)
})

test_that(".lsol_to_absolute is positive and finite", {
  v = get_const(".lsol_to_absolute")
  expect_true(is.finite(v))
  expect_gt(v, 0)
})
