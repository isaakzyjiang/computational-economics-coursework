Sheet 2: Programming in R
================

## a) Tracing assignments by hand

``` r
x <- 3
y <- 4 * x      # 12
z <- x - 2      # 1
w <- x^3        # 27
y <- y + 2      # 14
w <- x + y + 1  # 18, overwrites 27
z <- w / 2      # 9
c(x = x, y = y, z = z)
```

    ##  x  y  z 
    ##  3 14  9

## b) Polynomial evaluation

Horner’s scheme needs only one multiplication and one addition per
coefficient. Coefficients are ordered from the constant term upwards.

``` r
poly_eval <- function(coefficients, x0) {
  result <- 0
  for (a in rev(coefficients)) result <- result * x0 + a
  result
}
poly_eval(c(18, -1, 2, -3, 0, 4), 2)
```

    ## [1] 128

## c) Matrix multiplication

``` r
mat_mult <- function(A, B) {
  if (ncol(A) != nrow(B)) {
    message("Error: ncol(A) must equal nrow(B)")
    return(NULL)
  }
  C <- matrix(0, nrow(A), ncol(B))
  for (i in seq_len(nrow(A)))
    for (j in seq_len(ncol(B)))
      for (k in seq_len(ncol(A)))
        C[i, j] <- C[i, j] + A[i, k] * B[k, j]
  C
}
A <- matrix(1:6, nrow = 2)
B <- matrix(c(2, 0, 1, 1, 3, -1), nrow = 3)
mat_mult(A, B)
```

    ##      [,1] [,2]
    ## [1,]    7    5
    ## [2,]   10    8

``` r
all.equal(mat_mult(A, B), A %*% B)
```

    ## [1] TRUE

``` r
mat_mult(A, A)
```

    ## Error: ncol(A) must equal nrow(B)

    ## NULL

## d) Iteration matrix for a linear system

Off-diagonal entries of $T$ are $-A_{ij}/A_{ii}$ and the diagonal is 0,
so a zero on the diagonal of $A$ has to be rejected.

``` r
iteration_matrix <- function(A) {
  if (any(diag(A) == 0)) {
    message("Error: A has a zero on its diagonal")
    return(NULL)
  }
  T_mat <- -A / diag(A)
  diag(T_mat) <- 0
  T_mat
}
iteration_matrix(matrix(c(2, 8, 4, -1), 2, byrow = TRUE))
```

    ##      [,1] [,2]
    ## [1,]    0   -4
    ## [2,]    4    0

``` r
iteration_matrix(matrix(c(0, 1, 1, 2), 2))
```

    ## Error: A has a zero on its diagonal

    ## NULL

## e) Gradient descent

$f(x,y) = 4xy + 2x^2 + 2y^2 + 2 = 2(x+y)^2 + 2$

``` r
f      <- function(x, y) 4 * x * y + 2 * x^2 + 2 * y^2 + 2
f_grad <- function(v) c(4 * v[2] + 4 * v[1], 4 * v[1] + 4 * v[2])

gradient_descent <- function(x0, learning_rate, eps, grad = f_grad, max_iter = 1e5) {
  x <- x0
  for (i in seq_len(max_iter)) {
    x_new <- x - learning_rate * grad(x)
    if (sqrt(sum((x_new - x)^2)) < eps) return(list(x = x_new, iterations = i))
    x <- x_new
  }
  warning("no convergence within max_iter")
  list(x = x, iterations = max_iter)
}
gradient_descent(c(1, 1), 0.01, 1e-7)
```

    ## $x
    ## [1] 7.588271e-07 7.588271e-07
    ## 
    ## $iterations
    ## [1] 169

``` r
gradient_descent(c(3, 1), 0.01, 1e-7)$x
```

    ## [1]  1.0000008 -0.9999992

Every point on $x + y = 0$ is a minimum, so the starting point decides
which one is reached.
