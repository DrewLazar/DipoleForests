## exp_c_summary.R -- summary of the output of exp_c_start_warm.R
L=lapply(list.files(".","^o_.*rds$"),readRDS);A=do.call(rbind,lapply(L,`[[`,"A"));W=do.call(rbind,lapply(L,`[[`,"W"));C=do.call(rbind,lapply(L,`[[`,"C1"))
A=A[A$b<=6,];W=W[W$b<=2,]
A$r=A$cl/A$ca;A$big=cut(A$N,c(0,100,300,700));cat("nodes",nrow(A)," trees",nrow(unique(A[,1:2])),"\n")
S=function(x)data.frame(n=nrow(x),lower=mean(x$r<.999),same=mean(abs(x$r-1)<=.001),higher=mean(x$r>1.001),within2=mean(abs(x$r-1)<.02),med=median(x$r),q10=quantile(x$r,.1),q90=quantile(x$r,.9),gm=exp(mean(log(x$r))),agree=median(x$agree),solL=mean(x$sl),solA=mean(x$sa),time=sum(x$ta)/sum(x$tl))
print(round(S(A),3));print(round(do.call(rbind,lapply(split(A,A$kap),S)),3));print(round(do.call(rbind,lapply(split(A,A$big),S)),3));cat("sign test",binom.test(sum(A$r<.999),sum(abs(A$r-1)>.001))$p.value,"\n")
R=A[A$N==686,];print(R[,c("kap","b","r","agree","sl","sa","tl","ta","re")])
C$key=paste(C$kap,C$b,C$node);q=do.call(rbind,lapply(split(C,C$key),function(x)data.frame(kap=x$kap[1],N=x$N[1],rit=mean(x$it[x$bin])/mean(x$it[!x$bin]),rmed=median(x$it[x$bin])/median(x$it[!x$bin]),rs=mean(x$sec[x$bin])/mean(x$sec[!x$bin]),binwin=x$bin[which.min(x$crit)],share=sum(x$it[x$bin])/sum(x$it),sb=sum(x$bin),sc=sum(!x$bin))))
cat("candidates: nodes",nrow(q),"\n");print(round(sapply(q[,c("rit","rmed","rs","share","binwin")],function(v)c(median=median(v),min=min(v),max=max(v),mean=mean(v))),2));print(round(sapply(q[q$N>=200,c("rit","rmed","rs","share","binwin")],function(v)c(median=median(v),min=min(v),max=max(v),mean=mean(v))),2));print(colMeans(q[,c("sb","sc")]))
cat("warm: steps",nrow(W),"\n");W$it=W$warm/W$cold;W$gr=W$g0w/W$g0c;f=function(x)c(n=nrow(x),tot=sum(x$warm)/sum(x$cold),totpat=sum(x$pat)/sum(x$cold),med=median(x$it),worse=mean(x$it>1),gapmed=median(x$gr),g10=quantile(x$gr,.1),g90=quantile(x$gr,.9),gmax=max(x$gr),gpmed=median(x$g0p/x$g0c),chg=median(x$chg),rel=median(x$rel))
print(round(rbind(all=f(W),t(sapply(split(W,W$kap),f)),big=f(W[W$N>=200,]),step1=f(W[W$step==1,]),late=f(W[W$step>5,])),3))
cat("binary best at N>=200:",sum(q$binwin[q$N>=200]),"of",sum(q$N>=200)," all:",sum(q$binwin),"of",nrow(q),"\n")
R=A[A$N==686,];cat("roots",nrow(R),"lower",sum(R$r<.999),"same",sum(abs(R$r-1)<=.001),"higher",sum(R$r>1.001),"max higher",max(R$r),"min",min(R$r),"median",median(R$r),"\n")
cat("within 5%",mean(abs(A$r-1)<.05)," within10",mean(abs(A$r-1)<.1),"\n");cat("solve share: iterations of the 30-start stage\n")
