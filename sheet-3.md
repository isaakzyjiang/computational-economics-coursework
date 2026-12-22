Sheet 3: Weierstrass, convexity, Powell, conjugate gradients
================

## a) When does the Weierstrass theorem apply?

It needs a continuous function on a closed and bounded domain.

| Function       | Domain           | Applies? | Reason                                                          |
|----------------|------------------|----------|-----------------------------------------------------------------|
| $2x$           | $x < 3$          | no       | neither closed nor bounded below                                |
| $1/(1+e^{-x})$ | $\mathbb{R}$     | no       | unbounded; the bounds 0 and 1 are never attained                |
| $2x$           | $[3, 100]$       | yes      | continuous on a compact interval                                |
| $\tan x$       | $\mathbb{R}$     | no       | undefined at the zeros of $\cos x$, and the domain is unbounded |
| $y\sin x$      | closed unit disc | yes      | continuous on a compact set                                     |

## b) Convex sets

| Set              | Convex? | Reason                               |
|------------------|---------|--------------------------------------|
| $\mathbb{N}$     | no      | 1.5 lies between 1 and 2             |
| $\mathbb{R}$     | yes     | contains every segment               |
| range of $e^x$   | yes     | it is the interval $(0, \infty)$     |
| $\{1\}$          | yes     | the only segment is the point itself |
| closed unit disc | yes     | triangle inequality for the norm     |

## c) Convex functions

One violated chord inequality proves non-convexity:

``` r
violates <- function(f, a, b, l = 0.5) f(l * a + (1 - l) * b) > l * f(a) + (1 - l) * f(b)
c(sin_x4    = violates(function(x) sin(x^4), 0, (1.5 * pi)^(1/4)),
  cube_root = violates(function(x) x^(1/3), 0, 2),
  cubic     = violates(function(x) x^3, -4, 0),
  logistic  = violates(function(x) 1 / (1 + exp(-x)), 0, 5))
```

    ##    sin_x4 cube_root     cubic  logistic 
    ##      TRUE      TRUE      TRUE      TRUE

The other two are convex: $e^x$ has a positive second derivative, and
$(x+y)^2$ has a constant positive semi-definite Hessian.

``` r
eigen(matrix(2, 2, 2))$values
```

    ## [1] 4 0

Convexity matters because every local minimum is then a global one.

## d) Stopping criteria

Common choices are a small step $\|x^{(t+1)} - x^{(t)}\|$, a small
change in $f$, a small gradient norm, relative versions of these, and an
iteration or time limit as a safeguard.

## e) Powell’s conjugate directions

$k(x,y) = 2x^2 + y^2 - 2xy$, start $(-10, 0)$, directions $(0,1)$ and
$(1,0)$. For a quadratic $\frac12 x^\top Qx$ the exact line-search step
along $d$ is $-d^\top Qx / d^\top Qd$.

``` r
Q <- matrix(c(4, -2, -2, 2), 2)
line_min <- function(x, d) x - sum(d * (Q %*% x)) / sum(d * (Q %*% d)) * d

powell <- function(x, dirs, cycles) {
  for (cycle in seq_len(cycles)) {
    start <- x
    for (d in dirs) {
      x <- line_min(x, d)
      cat("cycle", cycle, " d = (", d, ")  x = (", x, ")\n")
    }
    pattern <- x - start
    if (sum(pattern^2) < 1e-20) break
    x <- line_min(x, pattern)
    cat("cycle", cycle, " pattern = (", pattern, ")  x = (", x, ")\n")
    dirs <- c(dirs[-1], list(pattern))
  }
  x
}
x_min <- powell(c(-10, 0), list(c(0, 1), c(1, 0)), cycles = 2)
```

    ## cycle 1  d = ( 0 1 )  x = ( -10 -10 )
    ## cycle 1  d = ( 1 0 )  x = ( -5 -10 )
    ## cycle 1  pattern = ( 5 -10 )  x = ( -6 -8 )
    ## cycle 2  d = ( 1 0 )  x = ( -4 -8 )
    ## cycle 2  d = ( 5 -10 )  x = ( -4.8 -6.4 )
    ## cycle 2  pattern = ( 1.2 1.6 )  x = ( 8.881784e-16 -1.776357e-15 )

The first two steps match the given points $(-10,-10)$ and $(-5,-10)$.
The method ends at the minimum $(0, 0)$.

## f) Conjugate gradients (Fletcher-Reeves)

The method requires a symmetric positive definite matrix:

``` r
A <- matrix(c(2, 0, -2,  0, 8, 0,  -2, 0, 4), 3, byrow = TRUE)
b <- c(1, 2, 3)
isSymmetric(A)
```

    ## [1] TRUE

``` r
eigen(A)$values
```

    ## [1] 8.000000 5.236068 0.763932

``` r
conjugate_gradient <- function(A, b, x, max_iter = length(b), tol = 1e-12) {
  r <- as.vector(b - A %*% x)
  d <- r
  for (i in seq_len(max_iter)) {
    if (sqrt(sum(r^2)) < tol) break
    Ad    <- as.vector(A %*% d)
    alpha <- sum(r^2) / sum(d * Ad)
    x     <- x + alpha * d
    r_new <- r - alpha * Ad
    d     <- r_new + sum(r_new^2) / sum(r^2) * d
    r     <- r_new
    cat(i, ": x = (", format(x, digits = 6), ")  |r| =", format(sqrt(sum(r^2)), digits = 3), "\n")
  }
  x
}
x_cg <- conjugate_gradient(A, b, c(1, 1, 1))
```

    ## 1 : x = ( 1.131034 0.213793 1.131034 )  |r| = 1.28 
    ## 2 : x = ( 2.375087 0.252602 2.062457 )  |r| = 0.625 
    ## 3 : x = ( 2.50 0.25 2.00 )  |r| = 5.25e-16

``` r
all.equal(x_cg, solve(A, b))
```

    ## [1] TRUE

In exact arithmetic, $n$ steps are enough for an $n \times n$ system.
