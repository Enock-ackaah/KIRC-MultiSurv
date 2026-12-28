# Illustrative baseline on completely synthetic data, not the published model.
library(survival)
set.seed(2027)
n <- 60L
x <- rnorm(n)
event_time <- rexp(n, rate=exp(0.4*x)/20)
censor_time <- rexp(n, rate=1/30)
d <- data.frame(time=pmin(event_time,censor_time),
                event=as.integer(event_time<=censor_time),x=x)
print(summary(coxph(Surv(time,event)~x,data=d,ties="efron")))
