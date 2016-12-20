# Implementation of aymptotic convergence for large `x`

(Note that the LaTeX equations are not rendered here but are kept that way for
ready copy-paste into other rendering environments.)

```{r}
devtools::load_all (".")
```

-----

If the data converge to the underlying power-law relationship, then the expected
value at some point $x\times \Delta x$ following an observed value of $y(x)$ will be,
\begin{equation}
    y = A \left(\frac{x}{x_0}\right)^{-\alpha+1},\ {\rm and}\, 
        y^\prime = A \left(\frac{x\cdot\Delta x}{x_0}\right)^{-\alpha+1},
\end{equation}
so that
\begin{equation}
    \frac{y^\prime}{y} = \Delta x^{-\alpha+1}.
\end{equation}

## Raw Values

The raw values look like this:
```{r plot1-raw-values}
dx <- 1.1
x <- cumprod (rep (dx, 50))
x <- x [x > 1 & x < 100]
a <- 2.2
x0 <- 2
n <- 2
y0 <- (x / x0) ^ (-a+1)
y1 <- 1 - paretoconv (x=x, a=a, x0=x0, n=n, cdf=TRUE)
plot (x, y0, "l", col="blue", log="xy", ylim=range (c (y0, y1)))
lines (x, y1, col="red")
points (x, y1, pch=1, col="red")
```
![](https://github.com/mpadge/paretoconv/blob/master/fig/wiki1-raw-values-1.png)

This shows that the lines themselves don't necessarily converge, yet the
gradients do, and thus convergence tests can only be performed on the gradients.

## Gradients

The ratios of consectuve points for `dx=1.1` are:
```{r plot2-ratios}
indx <- 2:length (x)
y0r <- y0 [indx] / y0 [indx - 1]
y1r <- y1 [indx] / y1 [indx - 1]
plot (x [indx - 1], y0r, "l", col="blue", ylim=range (c (y0r, y1r)), xlab="x")
lines (x [indx - 1], y1r, col="red")
```
![](https://github.com/mpadge/paretoconv/blob/master/fig/wiki1-ratios-1.png)

Both lines converge to the expected ratio of:
```{r}
dx ^ (-a + 1)
## [1] 0.8919259
```
```{r}
tail (y0r, n=1); tail (y1r, n=1)
## [1] 0.8919259
## [1] 0.8905734
```

-----

## Convergence Loop

A convergence loop looks something like this:
```{r convloop}
convloop <- function (dx=1.1, tol=0.05, xs=10, a=2.2, x0=2, n=2, quiet=TRUE)
{
    yold <- 1 - paretoconv (x=xs, a=a, x0=x0, n=n, cdf=TRUE)
    y <- 1 - paretoconv (x=xs * dx, a=a, x0=x0, n=n, cdf=TRUE)
    dy0 <- dx ^ (-a + 1) # expected value
    dy <- abs (y / yold - dy0) / (dx - 1)

    count <- 1
    while (dy > tol)
    {
        yold <- y
        xs <- xs * dx
        y <- 1 - paretoconv (x=xs, a=a, x0=x0, n=n, cdf=TRUE)
        dy <- abs (y / yold - dy0) / (dx - 1)
        if (!quiet)
            message ("[", count, "] (x,dy)=(", xs, ", ", dy, ")")
        count <- count + 1
    }
    # return x as mean of final two values
    list (count=count, x=mean (c (xs, xs / dx)))
}
```
Different values of `dx` give the following results
```{r run-convloop}
convloop (dx=1.01)
## $count
## [1] 92
## 
## $x
## [1] 24.60876
```
```{r}
convloop (dx=1.05)
## $count
## [1] 20
## 
## $x
## [1] 24.66785
```
```{r}
convloop (dx=1.1)
## $count
## [1] 11
## 
## $x
## [1] 24.75845
```
```{r}
convloop (dx=1.5)
## $count
## [1] 3
## 
## $x
## [1] 18.75
```
```{r}
convloop (dx=2)
## $count
## [1] 1
## 
## $x
## [1] 7.5
```
This suggests in turn that one could start with large values of `dx` and
decrease them until `count` exceeds, say, 5 or so. 

## Convergence of dx

A second try:
```{r convloop2}
convloop2 <- function (tol=0.05, xs=10, a=2.2, x0=2, n=2, quiet=TRUE)
{
    count <- 1
    dx <- 2
    while (count < 5)
    {
        res <- convloop (dx=dx, tol=tol, xs=xs, a=a, x0=x0, n=n, quiet=quiet)
        count <- res$count
        if (!quiet)
            message ("dx=", dx, " (count, x) = (", count, ", ", res$x, ")")
        dx <- sqrt (dx)
    }
    list (dx=dx^2, n=count, x=res$x)
}
convloop2 ()
## $dx
## [1] 1.189207
## 
## $n
## [1] 6
## 
## $x
## [1] 21.89207
```
The relationship between `tol` and resultant estimates of `x` is as expected:
```{r run-convloop2}
tol <- 5:1 / 100
res <- sapply (tol, function (i) {
                   pt0 <- proc.time ()[3]
                   c (convloop2 (tol=i)$x, proc.time ()[3] - pt0)
                })
res <- data.frame (x=res[1,], t=res[2,])
```
Then plot the results
```{r convplot}
cols <- c ("blue", "red")
plot.new ()
par (mar=c(5.1,4.1,2.1,4.1))
plot (tol, res$x, "l", ylab="x", col=cols [1])
points (tol, res$x, pch=1, col=cols [1])
par ("new"=TRUE)
plot (tol, res$t, "l", col=cols [2], xaxt="n", yaxt="n", xlab="", ylab="")
points (tol, res$t, pch=1, col=cols [2])
Axis (res$t, side=4)
legend ("topright", lwd=1, col=cols, bty="n", legend=c("x", "time"))
```
![](https://github.com/mpadge/paretoconv/blob/master/fig/wiki1-convplot-1.png)

------

## American civil war example

Use values for the American civil war data analysed by Colin Gillespie:
```{r civil-war, eval=FALSE}
x0 <- 20
alpha <- 2.21
pt0 <- proc.time ()
convloop2 (tol=0.05, xs=50, a=alpha, x0=x0, n=1, quiet=FALSE)
proc.time () - pt0
## $dx
## [1] 1.414214
##
## $n
## [1] 7
##
## $x
## [1] 341.4214
##   user  system elapsed 
## 71.516   0.000  71.516 
```
And that takes quite a long time (over one minute) but even that gets there in the end.