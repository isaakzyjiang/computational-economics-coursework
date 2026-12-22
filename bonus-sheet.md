Bonus sheet
================

## Exercise 1 a: Surface plot with contour lines

``` r
x <- y <- seq(-10, 10, by = 0.1)
f <- function(x,y) x^2/2 + sin(x) + y^2/2 - cos(y)
z <- outer(x, y, f)

pmat <- persp(
  x, y, z,
  theta= 30, phi= 20,
  expand= 1,
  col= 'lightpink',
  border= NA,
  xlab= "x", ylab = "y", zlab = "f(x,y)",
  ticktype = 'detailed'
)

cl <- contourLines(x, y, z, levels = pretty(range(z), 10))

for (line in cl) {
  zs <- rep(line$level, length(line$x))
  xy <- trans3d(line$x, line$y, zs, pmat)
  lines(xy, col = "black", lwd = 0.5)
}
```

![](bonus-sheet_files/figure-gfm/unnamed-chunk-1-1.png)<!-- -->

## Exercise 1 b: 3D surface

``` r
x=y<-seq(-5,5,0.01)

f=function(x,y){
  (sin(x)**2)-(cos(y)**2)
}

z=outer(x,y,f)

persp(
  x,y,z,
  theta=30,phi=20,
  col='lightblue',
  xlab='x',ylab='y',zlab='f(x,y)',
  ticktype='detailed',
  border=NA
)
```

![](bonus-sheet_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

## Exercise 2 a: Data frame: BMI

``` r
#1
df<-read.csv("data/persons.csv",header=TRUE)
head(df)
```

    ##       name height shoesize age gender weight
    ## 1 Person01    168       39  23      f     60
    ## 2 Person02    181       43  27      m     84
    ## 3 Person03    175       42  22      m     68
    ## 4 Person04    190       46  30      m     79
    ## 5 Person05    162       38  25      f     47
    ## 6 Person06    171       40  29      f     63

``` r
bmi=function(x,y){
  x/(y**2)
}

height<-df[,2]/100
weight<-df[,6]

df[,7]<-bmi(weight,height)
names(df)[7]<-'bmi'
head(df)
```

    ##       name height shoesize age gender weight      bmi
    ## 1 Person01    168       39  23      f     60 21.25850
    ## 2 Person02    181       43  27      m     84 25.64024
    ## 3 Person03    175       42  22      m     68 22.20408
    ## 4 Person04    190       46  30      m     79 21.88366
    ## 5 Person05    162       38  25      f     47 17.90886
    ## 6 Person06    171       40  29      f     63 21.54509

``` r
#2
for( i in 1:nrow(df)){
  if(df[i,7]>24 | df[i,7]<19){
    print(paste(i,df[i,1],'does not have a normal bmi'))
  }
}
```

    ## [1] "2 Person02 does not have a normal bmi"
    ## [1] "5 Person05 does not have a normal bmi"
    ## [1] "7 Person07 does not have a normal bmi"
    ## [1] "12 Person12 does not have a normal bmi"

``` r
#3
bmi_vals <- df$bmi

breaks <- seq(floor(min(bmi_vals)), ceiling(max(bmi_vals)), by = 1)

hist(
  bmi_vals,
  breaks= breaks,
  col= "blue",
  border= "white",
  main= "Distribution of BMI",
  xlab= "BMI",
  ylab= "Frequency"
)
```

![](bonus-sheet_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

## Exercise 3 a: Geometric sum

``` r
n=10
s=0

for(i in 0:n){
  s=s+(1/(2**i))
}
s
```

    ## [1] 1.999023

## Exercise 3 b: Sum of two squares

``` r
f=function(n){
  x<-seq_len(floor(sqrt(n)))
  for(i in 1:length(x)){
    for(j in 1:length(x)){
      if(n==i**2+j**2){
        print(paste('i=',i,'j=',j))
        print(paste(n,'=',i,'^2+',j,'^2'))
      }
    }
  }
}

f(100)
```

    ## [1] "i= 6 j= 8"
    ## [1] "100 = 6 ^2+ 8 ^2"
    ## [1] "i= 8 j= 6"
    ## [1] "100 = 8 ^2+ 6 ^2"

``` r
f(122)
```

    ## [1] "i= 1 j= 11"
    ## [1] "122 = 1 ^2+ 11 ^2"
    ## [1] "i= 11 j= 1"
    ## [1] "122 = 11 ^2+ 1 ^2"

## Exercise 4 a: Gradient of a least-squares objective

``` r
A=matrix(c(1,2,0,3),byrow=TRUE,nrow=2)
b=matrix(c(5,4),byrow=TRUE,nrow=2)
x=matrix(c(-1,1),byrow=TRUE, nrow=2)

f=function(A,b,x){
  z=2*t(A)%*%(A%*%x-b)
  return(z)
}
f(A,b,x)
```

    ##      [,1]
    ## [1,]   -8
    ## [2,]  -22

## Exercise 5 a: Hexadecimal conversion

``` r
sprintf('%x',243043)
```

    ## [1] "3b563"

## Exercise 5 b: Taylor approximation

``` r
library(pracma)
e=exp(1)
f=function(x){
  e^x+e^(-x)
}
x=seq(-5,5,0.01)
y=f(x)
plot(x,y,type='l',col='blue',ylab='f(x)',xlab='x',ylim=c(0,20))

taylor.poly=c(
  (e^1-e^(-1))/factorial(5),
  (e^1+e^(-1))/factorial(4),
  (e^1-e^(-1))/factorial(3),
  (e^1+e^(-1))/factorial(2),
  (e^1-e^(-1))/factorial(1),
  (e^1+e^(-1))/factorial(0)
  )
y.taylor=polyval(taylor.poly,x-1)
lines(x,y.taylor,col='red')
```

![](bonus-sheet_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

## Exercise 6 a: Optimality conditions

``` r
library(numDeriv)
```

    ## 
    ## Attaching package: 'numDeriv'

    ## The following objects are masked from 'package:pracma':
    ## 
    ##     grad, hessian, jacobian

``` r
f=function(x){
  x1<-x[1]
  x2<-x[2]
  3+2*x1+3*x2+2*(x1^2)+2*x1*x2+6*(x2^2)
}

X<-c(-9/22,-2/11)

G<-grad(f,X)
G
```

    ## [1]  0.000000e+00 -7.280087e-13

``` r
r<-1e-8

H<-hessian(f,X)
H
```

    ##      [,1] [,2]
    ## [1,]    4    2
    ## [2,]    2   12

``` r
ev<-eigen(H)$values
ev
```

    ## [1] 12.472136  3.527864

``` r
G_0<-all(abs(G)<=r)
ev_1<-all(ev>0)

if(G_0 & ev_1){
  print('x is a minimum of the function')
}else{
  print('x is not a minimum of the function')
}
```

    ## [1] "x is a minimum of the function"

## Exercise 7 a: Newton’s method in one dimension

``` r
library(Deriv)
f <- function(x) x**2 * sin(x-3) * exp(-0.5*x) 
f.prime <-Deriv(f,'x')
f.double.prime <-Deriv(f.prime,'x')
  
newton <- function(f.prime, f.double.prime, x0, tol) {
  x1=x0-f.prime(x0)/f.double.prime(x0)
  while(abs(x1-x0)>=tol){
    x0=x1
    x1=x0-f.prime(x0)/f.double.prime(x0)
  }
  return(x1)
}
newton(f.prime, f.double.prime, 5, 10**-6)
```

    ## [1] 4.513931
