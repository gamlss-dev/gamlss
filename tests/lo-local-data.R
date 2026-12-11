library(gamlss)

set.seed(25)
training <- data.frame(x = seq(0, 6, length.out = 60))
training$y <- with(training, 20 + sin(x) + rnorm(length(x), sd = 0.2))
control <- gamlss.control(trace = FALSE)
reference <- gamlss(y ~ lo(~x), data = training, control = control)

fit_local <- function(d) gamlss(y ~ lo(~x), data = d, control = control)
fits <- lapply(list(training), fit_local)
stopifnot(isTRUE(all.equal(fitted(fits[[1]]), fitted(reference))))

# An unrelated binding with the same name must not supply the smoother data.
d <- training[60:1, ]
d$x <- sample(d$x)
local_fit <- fit_local(training)
stopifnot(isTRUE(all.equal(fitted(local_fit), fitted(reference))))

newdata <- data.frame(x = c(1, 2))
original_prediction <- predict(reference, newdata = newdata, type = "response")
local_prediction <- predict(local_fit, newdata = newdata, data = training, type = "response")
stopifnot(isTRUE(all.equal(local_prediction, original_prediction)))
