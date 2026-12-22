# Computational Economics: coursework in R

Exercises on numerical methods and optimization from the course **Computational Economics**, University of Freiburg, summer term 2025.

Each `.Rmd` is the source; the matching `.md` is the rendered version with output and plots, readable directly on GitHub.

| File | Topics |
|---|---|
| [`sheet-1`](sheet-1.md) | IEEE 754 floating point, underflow and overflow, Taylor approximation, Hessians, multistart, Jacobi iteration |
| [`sheet-2`](sheet-2.md) | Horner's scheme, matrix multiplication, iteration matrices, gradient descent |
| [`sheet-3`](sheet-3.md) | Weierstrass theorem, convexity, Powell's conjugate directions, conjugate gradients |
| [`sheet-4`](sheet-4.md) | Steepest descent, Newton's method, BFGS (tested on the Rosenbrock function) |
| [`bonus-sheet`](bonus-sheet.md) | Surface plots, data frames, control flow, Taylor approximation, optimality conditions, 1-D Newton |

## Notes

- The bonus sheet is my submission from July 2025, lightly cleaned up. Sheets 1 to 4 were written with AI assistance (Claude) in December 2026, after the course; they are not official solutions.
- Course material (problem sheets, slides, videos) is not included. Tasks are only paraphrased.
- `data/persons.csv` is made-up data.

## Run it

```r
install.packages(c("rmarkdown", "pracma", "numDeriv", "Deriv"))
for (f in list.files(pattern = "\\.Rmd$")) rmarkdown::render(f)
```
