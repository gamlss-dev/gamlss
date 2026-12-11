library(gamlss)

set.seed(123)
age <- rep(seq(20, 70, length.out = 100), 2)
group <- factor(rep(c("A", "B"), each = 100))
response_mean <- ifelse(group == "A", 2 + 0.03 * age + sin(age / 8),
                        2.5 + 0.04 * age + cos(age / 10))
training <- data.frame(age, group, response = rnorm(length(age), response_mean, sd = 0.5))
rows <- c(25, 130)
newdata <- training[rows, c("age", "group")]
control <- gamlss.control(n.cyc = 100, trace = FALSE)
formulas <- list(
  response ~ pvc(age, by = group, lambda = 10000),
  response ~ pvc(age, by = group, df = 4),
  response ~ pvc(age, by = group)
)

withCallingHandlers({
  for (formula in formulas) {
    fit <- gamlss(formula, data = training, control = control)
    predicted <- predict(fit, newdata = newdata, data = training, type = "response")
    single <- predict(fit, newdata = newdata[1, , drop = FALSE], data = training,
                      type = "response")
    stopifnot(length(predicted) == 2, all(is.finite(predicted)),
              isTRUE(all.equal(unname(predicted[1]), unname(single))),
              isTRUE(all.equal(unname(fitted(fit)[rows]), unname(predicted),
                               tolerance = 1e-4)))
  }
}, warning = function(w) {
  if (grepl("non-list contrasts", conditionMessage(w), fixed = TRUE)) stop(w)
})
