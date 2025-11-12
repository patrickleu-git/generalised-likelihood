
# load library
library(MASS)
library(dplyr)

# define logit and expit functions
logit = function(p) log( p / (1-p) ) # inverse of logistic fct (qlogis)
expit = function(x) exp(x) / (1 + exp(x)) # logistic fct (plogis)


# Task 1: Generate Y0 and Y1 ----------------------------------------------

# sample size (getting ever closer to true parameter 1.5 when increasing N)
n = 3000

# set seed
set.seed(1234)

# generate Y_0 via inverse transform sampling
Y_0 = qchisq(runif(n), 8)

# generate Y_1 via inverse transform sampling
h = function(y) logit(pchisq(y))
hinv = function(x) qchisq(expit(x), 8)
F1 = function(y) expit(h(y) - 1.5)
Q1 = function(p) hinv(logit(p) + 1.5)

Y_1 = Q1(runif(n))

# plot the ecdfs
col = c("blue", "red")
plot(ecdf(Y_0), col = col[1], xlab = "", ylab = "", main = "ECDF")
lines(ecdf(Y_1), col = col[2])
legend(
  x = 18, y = 0.8, 
  legend = c("Y_0", "Y_1"), 
  col = col, 
  pch = c(19, 19), 
  horiz = T
)


# Categorise samples ------------------------------------------------------

# create df including group indication
df = tibble(Y = c(Y_0, Y_1), X = gl(2, n))

# create new column with categorisation and return as factor (i.e., ordered)
df$cat = with(df, cut(Y, breaks = c(-Inf, qchisq(1:3/4, 8), Inf), ordered.result = T))


# Estimation --------------------------------------------------------------

# run proportional odds logistic regression from MASS
model = polr(cat ~ X, data = df, Hess = T)
beta = coef(model)
se = sqrt(diag(vcov(model)))[names(beta)]

# confidence interval
ci = beta + qnorm(c(0.025, 0.975)) * se

# versus likelihood ratio confidence interval
lrci = confint(model, test = "LRT")

# the intervals are quite close
all.equal(ci, lrci)

# prof: in the normal linear regression, the three interval classes are equivalent.





