library(gamlss)

newdata <- data.frame(x = c(2.5, 5.5))

predict_local <- function() {
  d <- data.frame(y = sin(1:10), x = 1:10)
  fit <- gamlss(y ~ x, data = d, family = NO, trace = FALSE)
  stopifnot(isTRUE(all.equal(
    predict(fit, newdata = newdata),
    predict(fit, newdata = newdata, data = d)
  )))
}
predict_local()

# The formula and the original data can come from different environments.
model_formula <- y ~ x
fit_local <- function(formula) {
  d <- data.frame(y = sin(1:10), x = 1:10)
  gamlss(formula, data = d, family = NO, trace = FALSE)
}
fit <- fit_local(model_formula)
training_data <- data.frame(y = sin(1:10), x = 1:10)

# Predictions should use the data from fitting even when its name is shadowed.
d <- data.frame(y = sin(1:10), x = 11:20)
stopifnot(isTRUE(all.equal(
  predict(fit, newdata = newdata),
  predict(fit, newdata = newdata, data = training_data)
)))
stopifnot(isTRUE(all.equal(
  predictAll(fit, newdata = newdata),
  predictAll(fit, newdata = newdata, data = training_data)
)))

# Existing fitted objects do not carry a dedicated fitting environment.
global_fit <- gamlss(model_formula, data = training_data, family = NO,
                     trace = FALSE)
attr(global_fit, "data.environment") <- NULL
stopifnot(isTRUE(all.equal(
  predict(global_fit, newdata = newdata),
  predict(global_fit, newdata = newdata, data = training_data)
)))
