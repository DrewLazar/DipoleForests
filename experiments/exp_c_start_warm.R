## exp_c_start_warm.R -- start selection and warm starting on GBSG-2 (Sections S1 and S2)
##   R CMD SHLIB smo.c                                  build the SMO solver once
##   Rscript exp_c_start_warm.R <kappa 1..3> <first tree> <last tree>
##   Rscript exp_c_summary.R                            after trees 1 to 6 for each of the three kappa
suppressMessages({source("../R/engine.R");source("../real_data/prep_survset.R")});dyn.load("smo.so")
smo=function(K,C,a,tol=1e-4).C("smo",as.double(K),as.integer(nrow(K)),as.double(C),as.double(a),as.double(tol),as.integer(2e6),it=0L,g0=0,g=0)
clip=function(a,C,N){a=pmin(a,C);sp=sum(a[1:N]);sm=sum(a[-(1:N)]);if(sp>sm)a[1:N]=a[1:N]*sm/sp else if(sm>sp)a[-(1:N)]=a[-(1:N)]*sp/sm;a}
arg=as.integer(commandArgs(TRUE));e=prep_survset("../data/gbsg2.csv",log_skewed=TRUE,verbose=FALSE);dd=e$data;kap=c(.01,.05,.2)[arg[1]]
A=W=C1=NULL
for(b in arg[2]:arg[3]){f=DipoleForest$new(dd,"time","censor",e$covariates,M=1,nsize=20,kernel=e$kernel,tree_args=TA(kap),standardize=TRUE);f$fit(1000+b,1,FALSE)
 o=f$trees[[1]]$obj;p=o$.__enclos_env__$private;nd=Traverse(f$trees[[1]]$tree,filterFun=isNotLeaf)
 for(z in nd){p$X=z$data;p$subsetX=strtoi(rownames(p$X));p$sel=NULL;p$K.XX=unname(o$K.bi(as.matrix(p$X)));p$D=ncol(p$X);p$N=nrow(p$X);p$N2=2L*p$N;p$subpoms=o$createsubpoms();p$alpha=NULL;o$epsilon=o$compute_local_epsilon();N=p$N
  res=list();for(m in c("logrank","all")){o$init=m;o$ninit=1L;s0=o$n_solves;t0=proc.time()[[3]];s=p$optimizer();fv=as.numeric(p$K.XX%*%s$mupmdiff+s$w0);bt=p$betapm(fv)[[2]];res[[m]]=list(f=fv,crit=o$ridgedipolarcriterion(bt,p$K.XX,s$mupmdiff,s$w0),sol=o$n_solves-s0,sec=proc.time()[[3]]-t0,re=o$last_reorient)}
  ag=mean((res$logrank$f<0)==(res$all$f<0));A=rbind(A,data.frame(kap,b,N,cl=res$logrank$crit,ca=res$all$crit,agree=max(ag,1-ag),sl=res$logrank$sol,sa=res$all$sol,tl=res$logrank$sec,ta=res$all$sec,re=res$logrank$re))
  ## every candidate: covariate type, SMO iterations and libsvm time from a cold start, criterion after one solve
  o$init="all";Z=p$candidates();X=as.matrix(p$X);bin=NULL
  if(b==1L){for(k in seq_along(Z)){j=which(apply(X,2,function(x){v=Z[[k]]-x;max(v)-min(v)<1e-9}))[1];bt=p$betapm(Z[[k]])[[2]];if(all(bt[1:N]<=0)||all(bt[-(1:N)]<=0))next;r=smo(p$K.XX,kap*bt/o$epsilon,numeric(2*N));t0=proc.time()[[3]];s=p$solvedual(bt);C1=rbind(C1,data.frame(kap,b,node=z$name,N,cov=colnames(X)[j],bin=length(unique(X[,j]))==2,it=r$it,sec=proc.time()[[3]]-t0,crit=o$ridgedipolarcriterion(bt,p$K.XX,s$mupmdiff,s$w0)))}}
  ## warm start along the reorientation path from the log-rank start
  o$init="logrank";Zv=p$candidates()[[1]];bt=p$betapm(Zv)[[2]];C0=kap*bt/o$epsilon;a=NULL;old=Inf
  if(b<=2L)for(i in 0:250){cold=smo(p$K.XX,C0,numeric(2*N));if(!is.null(a)){w=smo(p$K.XX,C0,clip(a,C0,N));ap=ifelse(a>=Cp-1e-9*max(Cp)&Cp>0,C0,pmin(a,C0));w2=smo(p$K.XX,C0,clip(ap,C0,N));W=rbind(W,data.frame(kap,b,N,step=i,cold=cold$it,warm=w$it,pat=w2$it,g0c=cold$g0,g0w=w$g0,g0p=w2$g0,chg=mean(abs(C0-Cp)>1e-12),rel=sum(abs(C0-Cp))/sum(Cp)))}
   a=cold[[4]];Cp=C0;d=a[1:N]-a[-(1:N)];mu=o$epsilon*d;s=p$solvedual(bt);v=o$ridgedipolarcriterion(bt,p$K.XX,s$mupmdiff,s$w0);if(abs(v-old)<1e-3*v)break;old=v;bt=p$betapm(p$K.XX%*%s$mupmdiff+s$w0)[[2]];C0=kap*bt/o$epsilon}
 }
 saveRDS(list(A=A,W=W,C1=C1),sprintf("o_%d_%d.rds",arg[1],arg[2]));cat("kap",kap,"tree",b,"nodes",nrow(A),format(Sys.time()),"\n")}
