# Diagnostic version 2 avec fix
suppressMessages({
  library(rpart)
  library(treeClust)
  library(plotrix)
})

source("honestRpart.R")

set.seed(63)
n <- 500
n_test <- 200
f <- function(x) sin(2 * pi * x) + 0.3 * x^2

x <- runif(n)
y <- f(x) + rnorm(n)
x_test <- runif(n_test)
y_test <- f(x_test) + rnorm(n_test)

# Try data.frame instead of matrix
X1  <- data.frame(x1 = x)
X1t <- data.frame(x1 = x_test)

cat("Trying with data.frame...\n")
result <- tryCatch({
  blv <- boulevard(X1, y, ntree = 50, lambda = 0.8,
                   subsample = 0.8, leaf.size = 5,
                   xtest = X1t, ytest = y_test,
                   method = "random")
  cat("SUCCESS\n")
  cat("Length of testmse:", length(blv$testmse), "\n")
  cat("First 5 testmse:", blv$testmse[1:5], "\n")
  cat("Last 5 testmse:", tail(blv$testmse, 5), "\n")
}, error = function(e) {
  cat("ERROR with data.frame:", conditionMessage(e), "\n")
})

cat("\nTrying with matrix and explicit colnames...\n")
X1  <- matrix(x,      ncol = 1, dimnames = list(NULL, "x1"))
X1t <- matrix(x_test, ncol = 1, dimnames = list(NULL, "x1"))

result2 <- tryCatch({
  blv <- boulevard(X1, y, ntree = 50, lambda = 0.8,
                   subsample = 0.8, leaf.size = 5,
                   xtest = X1t, ytest = y_test,
                   method = "random")
  cat("SUCCESS\n")
  cat("Length of testmse:", length(blv$testmse), "\n")
  cat("First 5 testmse:", blv$testmse[1:5], "\n")
}, error = function(e) {
  cat("ERROR with named matrix:", conditionMessage(e), "\n")
})