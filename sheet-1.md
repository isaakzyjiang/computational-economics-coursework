Sheet 1: Floating point, Taylor, Hessian, iterative solvers
================

## a) Floating-point representation

An IEEE 754 single stores a sign bit, 8 exponent bits (bias 127) and 23
mantissa bits.

``` r
to_ieee754 <- function(x) {
  # Normalised, non-zero numbers only; extra mantissa bits are truncated.
  int_to_bits <- function(k, width) (k %/% 2^((width - 1):0)) %% 2
  exponent <- floor(log2(abs(x)))
  mantissa <- floor((abs(x) / 2^exponent - 1) * 2^23)
  paste(as.integer(x < 0),
        paste(int_to_bits(exponent + 127, 8), collapse = ""),
        paste(int_to_bits(mantissa, 23), collapse = ""))
}
to_ieee754(-1.25)
```

    ## [1] "1 01111111 01000000000000000000000"

Evaluation order decides whether a result survives rounding, underflow
and overflow:

``` r
c(naive = 40 + 1e50 - 20 - 1e50, reordered = (40 - 20) + (1e50 - 1e50))
```

    ##     naive reordered 
    ##         0        20

``` r
c(underflow = sqrt(0.1^500), root_first = sqrt(0.1)^500)
```

    ##  underflow root_first 
    ##      0e+00     1e-250

``` r
c(overflow = sqrt(3^1200), root_first = sqrt(3)^1200)
```

    ##      overflow    root_first 
    ##           Inf 1.873928e+286

40 is far below the spacing between doubles near 1e50, so it is lost in
the naive sum. For the powers, `0.1^500` underflows to 0 and `3^1200`
overflows to `Inf`; taking the root first keeps every intermediate value
in range.

## b) Taylor approximation

For $f(x) = 4\sin(x/2)$ at 0 the even derivatives vanish, so
$T_4(x) = 2x - x^3/12$.

``` r
f  <- function(x) 4 * sin(0.5 * x)
t4 <- function(x) 2 * x - x^3 / 12
curve(f, -5, 5, col = "blue", lwd = 2, ylim = c(-4, 4), ylab = "y")
curve(t4, add = TRUE, col = "red", lwd = 2)
legend("topleft", c("f", "4th-order Taylor"), col = c("blue", "red"), lwd = 2)
```

![](sheet-1_files/figure-gfm/taylor-1.png)<!-- -->

## c) Hessian: analytical vs. finite differences

$f(x,y,z) = 2xy^2z + \sqrt{z} + \sin(3x)$ at $(1,2,3)$.

``` r
g <- function(v) 2 * v[1] * v[2]^2 * v[3] + sqrt(v[3]) + sin(3 * v[1])
hess_exact <- function(x, y, z) {
  matrix(c(-9 * sin(3 * x), 4 * y * z, 2 * y^2,
           4 * y * z,       4 * x * z, 4 * x * y,
           2 * y^2,         4 * x * y, -z^(-1.5) / 4), nrow = 3)
}
exact   <- hess_exact(1, 2, 3)
numeric <- optimHess(c(1, 2, 3), g, control = list(ndeps = rep(1e-3, 3)))
exact
```

    ##          [,1] [,2]        [,3]
    ## [1,] -1.27008   24  8.00000000
    ## [2,] 24.00000   12  8.00000000
    ## [3,]  8.00000    8 -0.04811252

``` r
max(abs(exact - numeric))
```

    ## [1] 3.809712e-06

The analytical version is exact and cheap to evaluate but has to be
derived by hand. Finite differences work for any function, at the price
of extra evaluations and a step-size-dependent error.

## d) Improving the odds of finding the global minimum

A local optimizer only sees the basin it starts in, so restart it from
many points and keep the best.

``` r
wavy <- function(x) x^2 / 10 + 3 * sin(3 * x)
multistart <- function(f, lower, upper, n = 50) {
  runs <- lapply(runif(n, lower, upper), function(s) optim(s, f, method = "BFGS"))
  runs[[which.min(sapply(runs, `[[`, "value"))]]
}
set.seed(1)
single <- optim(8, wavy, method = "BFGS")
multi  <- multistart(wavy, -10, 10)
rbind(single = c(x = single$par, f = single$value),
      multi  = c(x = multi$par,  f = multi$value))
```

    ##                 x         f
    ## single  1.5592475 -2.755074
    ## multi  -0.5197487 -2.972786

## e) Jacobi iteration

Splitting off the diagonal $D$ gives $x^{(t+1)} = Tx^{(t)} + c$ with
$T = I - D^{-1}A$ and $c = D^{-1}b$. It converges for every start if and
only if the spectral radius of $T$ is below 1.

``` r
A <- matrix(c(9, 2, -3,  0, -7, 3,  -1, 0, 4), nrow = 3, byrow = TRUE)
b <- c(1, 2, 3)
T_mat <- diag(3) - A / diag(A)
c_vec <- b / diag(A)
max(Mod(eigen(T_mat)$values))
```

    ## [1] 0.3817173

``` r
x <- rep(0, 3)
for (i in 1:5) {
  x <- as.vector(T_mat %*% x + c_vec)
  cat(i, ":", format(x, digits = 6), "\n")
}
```

    ## 1 :  0.111111 -0.285714  0.750000 
    ## 2 : 0.4246032 0.0357143 0.7777778 
    ## 3 : 0.362434 0.047619 0.856151 
    ## 4 : 0.3859127 0.0812075 0.8406085 
    ## 5 : 0.3732678 0.0745465 0.8464782

``` r
solve(A, b)
```

    ## [1] 0.37552743 0.07594937 0.84388186

$A$ is also strictly diagonally dominant, which is sufficient for
convergence on its own.
