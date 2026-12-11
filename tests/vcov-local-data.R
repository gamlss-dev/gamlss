library(gamlss)

model_formula <- mpg ~ disp + offset(log(wt))
model_control <- gamlss.control(trace = FALSE)
reference <- gamlss(model_formula, sigma.formula = ~ wt, family = NO,
                    data = mtcars, control = model_control)

fit_local <- function(formula, data_new) {
  gamlss(formula, sigma.formula = ~ wt, family = NO,
         data = data_new, control = model_control)
}

fit <- fit_local(model_formula, mtcars)
stopifnot(isTRUE(all.equal(vcov(fit), vcov(reference))))

invisible(capture.output(withCallingHandlers(summary(fit), warning = function(w) {
  if (grepl("vcov has failed", conditionMessage(w), fixed = TRUE)) stop(w)
})))
