suppressPackageStartupMessages(library(gamlss))

set.seed(42)
training <- data.frame(x = seq_len(40))
training$y <- 1 + training$x / 10 + rnorm(nrow(training))
validation <- data.frame(x = 41:50)
validation$y <- 1 + validation$x / 10 + rnorm(nrow(validation))
fit <- gamlss(y ~ x, data = training, family = NO, trace = FALSE)
families <- c("NO", "GU")
penalties <- c(2, 3.84)

choose <- function(...) {
  chooseDist(fit, type = "extra", extra = families, k = penalties, ...)
}
choose_pred <- function(...) {
  chooseDistPred(fit, type = "extra", extra = families, newdata = validation, ...)
}

local({
  serial <- choose()
  serial_pred <- choose_pred()
  stopifnot(is.matrix(serial), identical(rownames(serial), families),
            identical(colnames(serial), as.character(penalties)),
            all(is.finite(serial)), is.numeric(serial_pred),
            setequal(names(serial_pred), families), all(is.finite(serial_pred)))

  cl <- parallel::makePSOCKcluster(2L)
  on.exit(parallel::stopCluster(cl))
  invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(gamlss))))
  parallel::clusterExport(cl, "training")

  supplied <- choose(parallel = "snow", ncpus = 2L, cl = cl)
  supplied_pred <- choose_pred(parallel = "snow", ncpus = 2L, cl = cl)
  stopifnot(isTRUE(all.equal(supplied, serial)),
            isTRUE(all.equal(supplied_pred, serial_pred)),
            identical(unlist(parallel::clusterCall(cl, identity, 1L)), c(1L, 1L)))
})
