Sheet 4: Steepest descent, Newton, BFGS
================

Test function for all methods: $k(x,y) = 2x^2 + y^2 - 2xy$, with its
minimum at the origin.

``` r
k      <- function(v) 2 * v[1]^2 + v[2]^2 - 2 * v[1] * v[2]
k_grad <- function(v) c(4 * v[1] - 2 * v[2], 2 * v[2] - 2 * v[1])
k_hess <- function(v) matrix(c(4, -2, -2, 2), 2)
```

## a) Steepest descent

``` r
steepest_descent <- function(x, iterations) {
  for (i in seq_len(iterations)) {
    d <- -k_grad(x)
    if (all(d == 0)) break
    step <- sum(d^2) / sum(d * (k_hess(x) %*% d))   # exact line search for a quadratic
    x <- x + step * d
    cat(i, ": step =", step, " x = (", x, ")  k =", k(x), "\n")
  }
  invisible(x)
}
steepest_descent(c(5, 5), 3)
```

    ## 1 : step = 0.25  x = ( 2.5 5 )  k = 12.5 
    ## 2 : step = 0.5  x = ( 2.5 2.5 )  k = 6.25 
    ## 3 : step = 0.25  x = ( 1.25 2.5 )  k = 3.125

## b), c) Newton’s method

``` r
newton <- function(x, grad, hess, tol = 1e-10, max_iter = 100) {
  for (i in seq_len(max_iter)) {
    g <- grad(x)
    if (sqrt(sum(g^2)) < tol) return(list(x = x, iterations = i - 1))
    x <- x - solve(hess(x), g)
  }
  warning("no convergence within max_iter")
  list(x = x, iterations = max_iter)
}
newton(c(-10, 0), k_grad, k_hess)
```

    ## $x
    ## [1] 0 0
    ## 
    ## $iterations
    ## [1] 1

One step is enough because Newton’s quadratic model is exact for a
quadratic function.

## d) What each method needs

| Method                       | Gradient | Hessian | Line search          |
|------------------------------|----------|---------|----------------------|
| Nelder-Mead                  | no       | no      | no                   |
| Powell                       | no       | no      | yes                  |
| Steepest descent             | yes      | no      | yes                  |
| Conjugate gradients (linear) | yes      | no      | no, closed-form step |
| Newton                       | yes      | yes     | optional             |
| BFGS                         | yes      | no      | yes                  |

## e) BFGS

BFGS replaces the inverse Hessian by an estimate that is updated from
successive gradients. No second derivatives and no linear solve are
needed, at the cost of a few more iterations.

``` r
bfgs <- function(x, f, grad, tol = 1e-8, max_iter = 500) {
  I <- diag(length(x))
  B <- I
  g <- grad(x)
  for (i in seq_len(max_iter)) {
    if (sqrt(sum(g^2)) < tol) return(list(x = x, iterations = i - 1))
    s <- -as.vector(B %*% g)
    step <- 1                                        # backtracking (Armijo) line search
    while (f(x + step * s) > f(x) + 1e-4 * step * sum(g * s) && step > 1e-12) step <- step / 2
    d <- step * s
    g_new <- grad(x + d)
    y <- g_new - g
    if (sum(d * y) > 1e-14) {                        # keeps B positive definite
      rho <- 1 / sum(d * y)
      B <- (I - rho * d %*% t(y)) %*% B %*% (I - rho * y %*% t(d)) + rho * d %*% t(d)
    }
    x <- x + d
    g <- g_new
  }
  warning("no convergence within max_iter")
  list(x = x, iterations = max_iter)
}
bfgs(c(-10, 0), k, k_grad)
```

    ## $x
    ## [1] 3.363823e-09 3.846315e-09
    ## 
    ## $iterations
    ## [1] 7

A harder check is the Rosenbrock function, whose minimum is at $(1, 1)$:

``` r
rosen      <- function(v) (1 - v[1])^2 + 100 * (v[2] - v[1]^2)^2
rosen_grad <- function(v) c(-2 * (1 - v[1]) - 400 * v[1] * (v[2] - v[1]^2), 200 * (v[2] - v[1]^2))
rosen_hess <- function(v) matrix(c(2 - 400 * v[2] + 1200 * v[1]^2, -400 * v[1], -400 * v[1], 200), 2)
start <- c(-1.2, 1)
rbind(newton = unlist(newton(start, rosen_grad, rosen_hess)),
      bfgs   = unlist(bfgs(start, rosen, rosen_grad)))
```

    ##        x1 x2 iterations
    ## newton  1  1          7
    ## bfgs    1  1         35
