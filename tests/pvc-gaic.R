library(gamlss)

set.seed(2026)
n <- 1000
x <- runif(n)
z <- ifelse(runif(n) < 0.6, 1, -1)
coefficient <- 0.3 * cos(3 * pi * x)
y <- 1 + sin(2 * pi * x) + z * coefficient + rnorm(n, 0, 0.2)
data <- data.frame(y, x, z)
fit <- gamlss(y ~ pb(x, method = "GAIC", k = log(n)) +
    pvc(x, by = z, method = "GAIC", k = log(n)), data = data, trace = FALSE)
smooth <- getSmo(fit, which = 2)

# The varying coefficient needs more than a linear fit to recover this curve.
stopifnot(smooth$edf > 3, sqrt(mean((smooth$beta.x - coefficient)^2)) < 0.1)
