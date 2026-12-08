# plot() on a default = "mgm" network must return the qgraph object, not the
# par() settings from plot.qgraph(), so that e.g. plot(net)$layout is usable.

library(bootnet)
pdf(NULL)
set.seed(1)

z <- rnorm(200)
data <- data.frame(V1 = z + rnorm(200), V2 = z + rnorm(200),
                   B1 = as.integer(z + rnorm(200) > 0))
net <- estimateNetwork(data, default = "mgm", verbose = FALSE)

p <- plot(net)
stopifnot(inherits(p, "qgraph"), is.matrix(p$layout))
