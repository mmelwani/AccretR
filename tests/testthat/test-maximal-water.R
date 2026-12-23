# Expected values are the hand calculations in notes/nickel-chromium-manganese-phosphorus.md for chondrites, in notes/comet-67p-composition.md for the current comets, in notes/ryugu-bennu-compositions.md for the asteroids, and in notes/maximal-water.md for the 2021 comet and ice.
materials <- list(CI = CI_composition, CM = CM_composition, CV = CV_composition, CO = CO_composition,
                  CK = CK_composition, CR = CR_composition, Comet_ice_rich = Comet_67P_ice_rich, Comet_dust_rich = Comet_67P_dust_rich,
                  Ryugu = Ryugu, Bennu = Bennu, Comet_2021 = v2_materials$Comet_67P, Ice = Water_ice)
expected <- c(CI = 16.559, CM = 10.295, CV = 2.511, CO = 0.894, CK = 2.547, CR = 3.762, Comet_ice_rich = 37.265, Comet_dust_rich = 29.920, Ryugu = 9.258, Bennu = 8.204, Comet_2021 = 45.774, Ice = 99.999)

test_that("maximal water is limited by the scarcer of hydrogen and oxygen", {
  water <- vapply(materials, function(m) AccretR_maximal_water(m[1], m[9]), numeric(1))
  expect_lt(max(abs(water - expected)), 0.001)
  expect_lte(max(water), 100)
})

test_that("each body gets its own limit", {
  expect_equal(AccretR_maximal_water(c(CM_composition[1], materials$Comet_2021[1]), c(CM_composition[9], materials$Comet_2021[9])), unname(expected[c("CM", "Comet_2021")]), tolerance = 1e-4)
})

test_that("a body of the pure 2021 comet is limited by oxygen", {
  result <- run_accretr(body = "Enceladus", material_list = list(list("Comet", v2_materials$Comet_67P)), material_prob = 1,
                        particle_radius_fn = runaway_growth, bootstrap_n = 4, cores = 2, seed = 1)
  # The 67P column adds up to 100.001 wt. %, and AccretR() normalizes it.
  expect_equal(result[["Mean maximum H2O wt. %"]], 45.774, tolerance = 1e-4)
})

test_that("a body of pure comet 67P, Ryugu or Bennu is limited by hydrogen", {
  for (name in c("Comet_ice_rich", "Comet_dust_rich", "Ryugu", "Bennu")) {
    result <- run_accretr(body = "Enceladus", material_list = list(list(name, materials[[name]])), material_prob = 1,
                          particle_radius_fn = runaway_growth, bootstrap_n = 4, cores = 2, seed = 1)
    expect_equal(result[["Mean maximum H2O wt. %"]], expected[[name]], tolerance = 1e-4, info = name)
  }
})

test_that("the surface temperature uses the oxygen limit", {
  result <- run_accretr(body = "Europa", material_list = list(list("Comet", v2_materials$Comet_67P)), material_prob = 1,
                        particle_radius_fn = embryos_100km, bootstrap_n = 2, cores = 2, seed = 1)
  # By hand for 4.799e22 kg and 1560.8 km: 30 K + 1026 K from impacts - 37 K from melting - 247 K from vaporization. With hydrogen alone it would be 431 K.
  expect_equal(result[["Mean surface temperature, upper limit without radiation (K)"]], 772.2, tolerance = 0.005)
})
