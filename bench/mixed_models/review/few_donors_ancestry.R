# Makes: (1) null calibration of suez local-ancestry tests with few donors, against lm on donor means;
#   (2) power of p_geno against min per-ancestry p at matched 5% gene-level error. Inputs: out/LA2*, data/LA2*. Outputs: printed.
# How to run: cd /path/to/suez_bench; Rscript review/few_donors_ancestry.R
suppressPackageStartupMessages({library(data.table); library(suez, lib.loc="lib/fix"); library(doMC)}); registerDoMC(3); setDTthreads(1); options(width=160)
if(!length(commandArgs(TRUE))) for(n in c(20,40,80)) for(per in c(2,4)){ set.seed(100*n+per); S=3000; q=rbeta(n,6,2)
  H0=t(replicate(S,rbinom(n,2,q))); H1=2-H0; f=runif(S,.2,.8); D0=matrix(rbinom(S*n,H0,f),S); D1=matrix(rbinom(S*n,H1,f),S)
  nm=list(paste0("s",1:S),paste0("d",1:n)); for(v in c("H0","H1","D0","D1")){m=get(v); dimnames(m)=nm; assign(v,m)}
  don=rep(1:n,each=per); cond=rep(0:1,length.out=n*per); Y=t(replicate(S,rnorm(n,0,sqrt(.5))[don]+rnorm(n*per,0,sqrt(.5)))); rownames(Y)=paste0("g",1:S)
  r=as.data.table(suppressMessages(map_interaction_qtl(Y,NULL,data.frame(geneid=rownames(Y),chr=1,left=1e6*(1:S),right=1e6*(1:S)+1),data.frame(snpid=nm[[1]],chr=1,pos=1e6*(1:S)),data.frame(individual=nm[[2]][don],condition=cond),normalization_approach="none",permutation_approach="none",cisdist=1000,local_ancestry=list(dosage=list(anc0=D0,anc1=D1),hapcount=list(anc0=H0,anc1=H1)))))
  Ym=t(rowsum(t(Y),don)/per); i=match(r$cis_snp,nm[[1]]); pm=t(sapply(i,function(s){z=summary(lm(Ym[s,]~H0[s,]+D0[s,]+D1[s,]))$coefficients; z[match(c("D0[s, ]","D1[s, ]"),rownames(z)),4]}))
  x=cbind(as.matrix(r[,.(p_anc0,p_anc1,p_geno,p_het,p_interact,p_interact_anc0,p_interact_anc1)]),mean_anc0=pm[,1],mean_anc1=pm[,2])
  cat("donors",n,"samples each",per,"tests",nrow(x),"\n"); print(round(rbind(f05=colMeans(x<.05,na.rm=TRUE),f01=colMeans(x<.01,na.rm=TRUE),f001=colMeans(x<.001,na.rm=TRUE)),4)) }
for(sc in c("LA2_rep2","LA2_rep4","LA2_unbal")){ s=fread(sprintf("out/%s/suez__all_cov.tsv.gz",sc)); t=fread(sprintf("data/%s/truth.tsv",sc))
  a=s[,.(joint=p_joint[1],mn=min(p,na.rm=TRUE)),by=.(gene,snp)][is.finite(joint)&is.finite(mn)][,.(joint=min(joint,na.rm=TRUE)*.N,mn=min(mn)*.N),by=gene]; a[,type:=t$type[match(gene,t$gene)]]
  pw=function(a) sapply(c("joint","mn"),function(v){h=quantile(a[type=="null"][[v]],.05); tapply(a[[v]]<=h,a$type,mean)[c("shared","spec_anc0","spec_anc1")]})
  set.seed(1); b=replicate(500,{w=pw(a[,.SD[sample(.N,.N,TRUE)],by=type]); w[,1]-w[,2]}); cat(sc,"\n"); print(cbind(pw(a),lo=apply(b,1,quantile,.025),hi=apply(b,1,quantile,.975))) }
