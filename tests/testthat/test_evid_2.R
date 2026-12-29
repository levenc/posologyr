mod_run001 <- list(
  ppk_model = rxode2::rxode({
    centr(0) = 0; depot(0) = 0
    TVCl = THETA_Cl; TVVc = THETA_Vc; TVKa = THETA_Ka
    Cl = TVCl*exp(ETA_Cl); Vc = TVVc*exp(ETA_Vc); Ka = TVKa*exp(ETA_Ka)
    K20 = Cl/Vc; Cc = centr/Vc
    d/dt(depot) = -Ka*depot
    d/dt(centr) = Ka*depot - K20*centr
    d/dt(AUC) = Cc
  }),
  error_model = function(f, sigma) { dv <- cbind(f, 1); sqrt(diag(dv %*% sigma %*% t(dv))) },
  theta = c(THETA_Cl = 4.0, THETA_Vc = 70.0, THETA_Ka = 1.0),
  omega = lotri::lotri({ETA_Cl + ETA_Vc + ETA_Ka ~ c(0.2, 0, 0.2, 0, 0, 0.2)}),
  sigma = lotri::lotri({prop + add ~ c(0.05, 0.0, 0.00)})
)
plain <- data.frame(ID = 1, TIME = c(0, 1, 14), DV = c(NA, 25, 5.5),
                    AMT = c(2000, 0, 0), EVID = c(1, 0, 0), DUR = c(0.5, NA, NA))
evid2_at <- function(times) {
  d <- rbind(plain, data.frame(ID = 1, TIME = times, DV = NA, AMT = 0, EVID = 2, DUR = NA))
  d[order(d$TIME), ]
}

test_map_1 <- function(){
  set.seed(1)
  poso_estim_map(dat = plain,prior_model = mod_run001,
                 return_model = FALSE)$eta
}
test_map_2 <- function(){
  set.seed(1)
  poso_estim_map(dat = evid2_at(c(6, 10)), prior_model = mod_run001,
                 return_model = FALSE)$eta
}
test_that("EVID 2 records do not shift the pairing of obs and pred for MAP estimation", {
  expect_equal(test_map_1(),
               test_map_2())
}
)

test_mean_1 <- function(){
  set.seed(1)
  poso_estim_mean(dat = plain,prior_model = mod_run001,
                  return_model = FALSE)$eta
}
test_mean_2 <- function(){
  set.seed(1)
  poso_estim_mean(dat = evid2_at(c(6, 10)), prior_model = mod_run001,
                  return_model = FALSE)$eta
}
test_that("EVID 2 records do not shift the pairing of obs and pred for mean estimation", {
  expect_equal(test_mean_1(),
               test_mean_2())
}
)

test_sir_1 <- function(){
  set.seed(1)
  mean(poso_estim_sir(plain,mod_run001)$eta$ETA_Cl)
}
test_sir_2 <- function(){
  set.seed(1)
  mean(poso_estim_sir(evid2_at(c(6,10)),mod_run001)$eta$ETA_Cl)
}
test_that("EVID 2 records do not shift the pairing of obs and pred for sir estimation", {
  expect_equal(test_sir_1(),
               test_sir_2())
}
)
