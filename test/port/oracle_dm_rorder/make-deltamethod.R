suppressMessages(library(metafor)); out<-commandArgs(TRUE)[1]; con<-file(out,"w")
V2<-matrix(c(.04,.012,.012,.09),2); V3<-matrix(c(.05,.01,0,.01,.08,.02,0,.02,.06),3); hx<-function(x) paste(sprintf("%a",as.numeric(x)),collapse=" ")
# x values are multiples of 1/64, so that R and Julia read the same doubles
set.seed(1); b2<-lapply(1:12,function(i) round(rnorm(2,.5,1)*64)/64); b3<-lapply(1:12,function(i) round(rnorm(3,.5,1)*64)/64)
f2<-list(prod=function(a,b) a*b, ratio=function(a,b) a/b, poly=function(a,b) a*a*b+b*b-a, sq=function(a,b) sqrt(a*a+b*b+1))
f3<-list(m=function(x) c(x[1]+x[2]+x[3],x[1]*x[2],x[3]/(1+x[1]*x[1])), one=function(x) x[1]*x[2]*x[3]+x[3]*x[3], two=function(x) c(sqrt(2+x[1]*x[1]),x[2]/(3+x[3]*x[3])))
for(o in 1:3){ for(i in 1:12){ for(n in names(f2)){r<-suppressWarnings(deltamethod(b2[[i]],V2,fun=f2[[n]],order=o)); cat("2",i,n,o,hx(b2[[i]]),"|",hx(r$vcov),"\n",file=con)}
 for(n in names(f3)){r<-suppressWarnings(deltamethod(b3[[i]],V3,fun=f3[[n]],order=o)); cat("3",i,n,o,hx(b3[[i]]),"|",hx(r$vcov),"\n",file=con)}
 r<-deltamethod(b2[[i]][1],.25,fun=function(x) x*x*x/(1+x*x),order=o); cat("1",i,"u",o,hx(b2[[i]][1]),"|",hx(r$vcov),"\n",file=con)}}
r<-deltamethod(c(.42,-.17),matrix(c(.031,0,0,0),2),fun=function(a,b) b,order=2); cat("2 0 zero 2",hx(c(.42,-.17)),"|",hx(r$vcov),"\n",file=con)
close(con)
