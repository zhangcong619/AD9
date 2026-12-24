# AD9  |  R source only  |  A14
# Local input directory: AD9_Stage5_0_14/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_14.zip
# Archive SHA-256: fd22b16aa4383462ef941ce4cf0689f7c11b8c64f9904e375ffed3e55bf1444f
# Original R SHA-256: 31deeb1b6e165be8ce34a7b9349297d84133d8cb8361abd4e2d19152ed1dcb81
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 | Stage 5.0.14 | NAD branch expression, amyloid cargo and lysosomal readouts
# source("E:/AD9/Stage5_0_14_AD9.R",encoding="UTF-8")
# Optional: set AD9_5014_MODE=full, AD9_PYTHON=..., AD9_5014_RAW=... to download and extract the public source matrices with the local optional Python reader. AD9_ROOT overrides the working directory.
local({
main<-function(){
 old<-options(stringsAsFactors=FALSE,OutDec=".",digits=12,warn=1,scipen=0)
 on.exit(options(old),add=TRUE)
 seed0<-if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))get(".Random.seed",envir=.GlobalEnv)else NULL
 kind0<-RNGkind()
 on.exit({do.call(RNGkind,as.list(kind0))
   if(!is.null(seed0))assign(".Random.seed",seed0,envir=.GlobalEnv)
   else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
 RNGkind('Mersenne-Twister','Inversion','Rejection')
 oldcoll<-Sys.getlocale('LC_COLLATE')
 invisible(Sys.setlocale('LC_COLLATE','C'))
 on.exit(invisible(Sys.setlocale('LC_COLLATE',oldcoll)),add=TRUE)
 root<-Sys.getenv("AD9_ROOT","E:/AD9/")
 dir.create(root,showWarnings=FALSE,recursive=TRUE)
 stopifnot(dir.exists(root));root<-normalizePath(root,winslash="/")
 wd<-setwd(root);on.exit(setwd(wd),add=TRUE)
 proj<-file.path(root,"AD9_Stage5_0_14")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="b0cff69d5726ecdc2bdfffc6cf67b9c2")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)

 mf<-read.csv(file.path(I,"MD5.csv"))
 stopifnot(all(grepl("^[A-Za-z0-9_]+[.](csv|zip|rds|csv[.]gz|tsv[.]gz|py)$",mf$file)),!anyDuplicated(mf$file))
 bad<-which(is.na(match(mf$md5,unname(tools::md5sum(file.path(I,mf$file))))))
 if(length(bad)||!identical(mf$md5,unname(tools::md5sum(file.path(I,mf$file)))))stop("Inputs changed. Use a fresh output root.")
 out<-file.path(proj,"Rebuild",format(Sys.time(),"%Y%m%d_%H%M%S"))
 while(dir.exists(out))out<-paste0(out,"_1")
 for(n in c("Results","Figures","Report","Audit"))dir.create(file.path(out,n),recursive=TRUE)
 O<-file.path(out,"Results");Figs<-file.path(out,"Figures");audit<-file.path(out,"Audit")


 cache<-file.path(out,"Derived")



# ----- 01  base -----
join<-function(xs){z<-do.call(rbind,unname(xs));rownames(z)<-NULL;z}
many<-function(x,f)join(lapply(x,f))
rd<-function(x,dr=I)read.csv(file.path(dr,x),check.names=FALSE,stringsAsFactors=FALSE)
put<-function(x,n,d=O)write.csv(x,file.path(d,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
pn<-function(n,z){put(z,n);invisible(z)}
outRead<-function(i){p<-list.files(O,sprintf("^%02d_",i),full.names=TRUE);stopifnot(length(p)==1);read.csv(p,check.names=FALSE)}


# ----- 02  mode -----
# The compact matrices are sufficient for all R analyses. Full mode re-extracts all data.
mode14<-Sys.getenv("AD9_5014_MODE","offline")
stopifnot(mode14%in%c("offline","full"))
if(mode14=="full"){
 py<-Sys.getenv("AD9_PYTHON","python");raw<-Sys.getenv("AD9_5014_RAW",file.path(proj,"RawCache"))
 dir.create(raw,recursive=TRUE,showWarnings=FALSE);dir.create(cache,recursive=TRUE)
 rc<-system2(py,shQuote(c("-B",file.path(I,"rebuild.py"),raw,cache)))
 if(rc!=0)stop("Public-file reader did not complete. Inspect the source cache and Python environment.")
 ck<-c(paste0(c("Fresh","Frozen","MTG","DLPFC"),".csv.gz"),"iMGL.csv","Phag.csv","Migration.csv","Experiments.csv","Functional.csv")
 comp<-function(f)isTRUE(all.equal(rd(f),rd(f,cache),tolerance=1e-8))
 ok<-data.frame(file=ck,match=vapply(ck,comp,logical(1)));put(ok,"Refetched",audit)
 stopifnot(all(ok$match))
 # Use the freshly generated tables for estimation.
 origin<-I
 rd<-function(x,dr=if(x%in%ck)cache else origin)read.csv(file.path(dr,x),check.names=FALSE,stringsAsFactors=FALSE)
}


# ----- 03  brain -----
D<-if(mode14=="full")cache else I;core<-c("Fresh","Frozen");co<-c(core,"MTG","DLPFC");files<-paste0(co,".csv.gz")
pan<-rd("Panel.csv");sets<-split(pan$gene,pan$module);K<-sets$Kyn
M<-c("Recognition","Lysosome");ctrl<-"Reference";Y<-c(K,M);full<-c(Y,ctrl)
nu<-function(x)length(unique(x))
grp<-function(x,by,f)many(split(x,do.call(paste,c(x[by],list(sep="|")))),f)
readin<-function(s){
 x<-read.csv(file.path(D,s),colClasses=c(rep("character",11),rep("numeric",3+2*nrow(pan))),check.names=FALSE,na.strings=c("","NA"))
 stopifnot(ncol(x)==14+2*nrow(pan),all(x$n>=1),all(x$lib>0),all(x[K]>=0),all(x[paste0("det_",K)]<=x$n))
 x
}
h<-many(files,readin)
h$id<-paste(h$cohort,h$donor,sep=".")
h$key<-paste(h$id,h$state,sep=".")
stopifnot(!anyDuplicated(paste(h$key,h$half)),!anyNA(h[c("bank","id","state","diagnosis")]))
num<-c("n","lib",pan$gene,paste0("det_",pan$gene))
a<-h[!duplicated(h$key),];a[num]<-rowsum(as.matrix(h[num]),h$key,reorder=FALSE)
a<-a[order(a$key),];a$half<-NULL
# HC3 sandwich, t reference. Influence diagnostic is exact with design matrix held fixed.
robust<-function(y,X,j=2L){
 X<-as.matrix(X);y<-as.numeric(y);n<-length(y)
 bad<-data.frame(beta=NA_real_,se=NA_real_,lo=NA_real_,hi=NA_real_,p=NA_real_,maxh=NA_real_,loo_min=NA_real_,loo_max=NA_real_)
 if(n<10||n-ncol(X)<5||qr(X)$rank<ncol(X))return(bad)
 W<-solve(crossprod(X),t(X));est<-W%*%y;h<-colSums(t(X)*W)
 if(max(h)>.99999)return(bad)
 z<-drop(y-X%*%est)*W[j,]/(1-h)
 b<-est[j];se<-sqrt(sum(z^2));df<-n-ncol(X);l<-qt(.975,df)*se
 data.frame(beta=b,se=se,lo=b-l,hi=b+l,p=2*stats::pt(-abs(b/se),df),maxh=max(h),loo_min=min(b-z),loo_max=max(b-z))
}
set.seed(5014)
genes<-c("HAAO","QPRT","NAMPT");primary<-c(genes,"D","B")
ad<-"Alzheimer disease";no<-"normal"
main<-c("Fresh","Frozen")
adjust<-function(x,what="p",target="q",method="BH"){
 if(!is.null(x))x[[target]]<-p.adjust(x[[what]],method=method)
 x
}
summ<-function(x){
 d<-x[c("cohort","bank","donor","id","diagnosis","state","age","sex","cerad","braak","pmi","site","n","lib")]
 d$yrs<-suppressWarnings(as.numeric(sub("^([0-9]+).*","\\1",d$age)))
 d[genes]<-x[genes]*1e6/x$lib
 d[paste0("pct",genes)]<-x[paste0("det_",genes)]*100/x$n
 d$D<-(d$HAAO+d$QPRT)/2
 d$B<-log2((1+d$NAMPT)/(1+d$D))
 d$Bal01<-log2((.1+d$NAMPT)/(.1+d$D));d$Bal5<-log2((5+d$NAMPT)/(5+d$D))
 d$equal<-log2(1+d$NAMPT)-(log2(1+d$HAAO)+log2(1+d$QPRT))/2
 d$countRatio<-log2((x$NAMPT+.5)/((x$HAAO+x$QPRT)/2+.5))
 d$ref<-1000*rowSums(x[sets$Reference])/x$lib
 d$Sref<-1000*x$NAMPT/pmax(1,rowSums(x[sets$Reference]))
 d$Dref<-500*(x$QPRT+x$HAAO)/pmax(1,rowSums(x[sets$Reference]))
 d
}
A<-summ(a)
# Signed differences. Never select genes by effect size. Correction includes both opposite directions.
stat13<-function(d,metrics=primary,boot=FALSE){
 n<-nrow(d);if(is.null(n)||n==0)return(NULL)
 bs<-if(boot&&n>=10)matrix(sample.int(n,5000*n,replace=TRUE),n)else NULL
 many(metrics,function(k){
  x<-d[[k]];v<-sd(x);a<-mean(x)
  stopifnot(all(is.finite(x)))
  pos<-sum(x>1e-9);neg<-sum(x< -1e-9)
  se<-v/sqrt(n);ok<-n>=10&&is.finite(v)&&v>0
  p<-if(ok)2*stats::pt(-abs(a/se),n-1)else NA_real_
  lim<-if(!ok)c(NA,NA)else if(is.null(bs))a+c(-1,1)*qt(.975,n-1)*se else quantile(colMeans(matrix(x[bs],n)),c(.025,.975),names=FALSE)
  loo<-if(n>=2)range((sum(x)-x)/(n-1))else c(NA,NA)
  data.frame(cohort=d$cohort[1],metric=k,n=n,meanH=if(paste0("H_",k)%in%names(d))mean(d[[paste0("H_",k)]])else NA,
    meanT=if(paste0("T_",k)%in%names(d))mean(d[[paste0("T_",k)]])else NA,
    avg=a,lo=lim[1],hi=lim[2],median=median(x),up=pos,down=neg,ties=n-pos-neg,se=se,
    loo_lo=loo[1],loo_hi=loo[2],p=p,p_sign=if(n>=10&&pos+neg>0)binom.test(pos,pos+neg)$p.value else NA)
 })
}
dual<-function(x)adjust(adjust(x),"p_sign","q_sign")
byco<-function(d,f)grp(d,"cohort",f)
modules<-list(Recognition=c("TREM2","MSR1","CD36","MERTK","AXL","ITGAM","ITGB2"),
 Proteases=c("CTSA","CTSB","CTSL","CTSS","LGMN"),
 Acidification=c("ATP6V1A","ATP6V1B2","ATP6V0D1","ATP6V0A1","ATP6V1H"),
 Reference=sets$Reference)
M<-names(modules)[1:3]
scores<-function(d,L=modules){
 for(k in names(L)){
  u<-L[[k]]
  v<-log2(d[u]+1);j<-rowSums(!is.na(v))
  d[[k]]<-ifelse(j>=ceiling(length(u)*.6),rowMeans(v,na.rm=TRUE),NA_real_)
 }
 d$Gap<-d$Recognition-(d$Proteases+d$Acidification)/2
 d$B<-log2((1+d$NAMPT)/(1+(d$HAAO+d$QPRT)/2));d$D<-(d$HAAO+d$QPRT)/2
 d$logS<-log2(d$NAMPT+1);d$logD<-log2(d$D+1)
 d$B01<-log2((.1+d$NAMPT)/(.1+d$D));d$B5<-log2((5+d$NAMPT)/(5+d$D))
 d$Beq<-log2(1+d$NAMPT)-(log2(1+d$HAAO)+log2(1+d$QPRT))/2
 d
}
fn<-c(M,"Gap");allm<-c(primary,fn,"Reference","logS","logD","B01","B5","Beq")
panall<-unname(unlist(modules))
stopifnot(!anyDuplicated(panall),!any(genes%in%panall))
states<-function(raw){
 d<-summ(raw);d[panall]<-raw[panall]*1e6/raw$lib
 scores(d)
}
A<-states(a);met<-c("n","lib",allm,panall)

pair<-function(d,s="ADAM",base="Homeo",cut=20){
 x<-d[d$state==s&d$n>=cut,];y<-d[d$state==base&d$n>=cut,]
 ii<-intersect(x$id,y$id)
 if(!length(ii))return(NULL)
 x<-x[match(ii,x$id),];y<-y[match(ii,y$id),]
 stopifnot(!anyDuplicated(x$id),identical(x$id,y$id),identical(x$diagnosis,y$diagnosis))
 u<-x[c("cohort","id","diagnosis","bank","yrs","sex","cerad","braak","pmi","site")]
 u$target<-s;u$reference<-base
 u[paste0("T_",met)]<-x[met];u[paste0("H_",met)]<-y[met];u[met]<-x[met]-y[met]
 u
}
mainset<-subset(A,cohort%in%main&diagnosis%in%c(ad,no)&bank!="H"&yrs>=18&sex%in%c("female","male"))
clin<-pair(mainset)
prim<-subset(clin,diagnosis==ad);ctl<-subset(clin,diagnosis==no)
stopifnot(identical(as.numeric(table(prim$cohort)),c(47,141)),all(table(ctl$cohort)==22))
sea<-pair(subset(A,cohort%in%c("MTG","DLPFC")),"Micro-PVM_3-SEAAD","Micro-PVM_2",10)
hi<-subset(sea,diagnosis=="High");paired<-rbind(prim,hi)
pn("01_Modules",many(names(modules),function(k)data.frame(program=k,gene=modules[[k]])))
pn("02_Donor_pairs",rbind(clin,sea))
pn("03_State_means",dual(byco(prim,function(d)stat13(d,c(primary,fn),TRUE))))
pn("04_SEA_high_means",dual(byco(hi,function(d)stat13(d,c(primary,fn),TRUE))))
pn("05_Control_means",dual(byco(ctl,function(d)stat13(d,c(primary,fn),TRUE))))
covX<-function(d,state="",extra=FALSE){
 z<-if(state=="")cbind(1,log2(d$T_lib),log2(d$H_lib)) else cbind(1,log2(d[[paste0(state,"lib")]]))
 if(nu(d$bank)>1)z<-cbind(z,model.matrix(~bank,d)[,-1,drop=FALSE])
 if(extra)z<-cbind(z,log2(d$T_n),log2(d$H_n))
 z
}
assoc<-function(d,outcomes=fn,k="B",pre="",extra=FALSE,alt=NULL){
 z<-covX(d,pre,extra)
 x<-d[[paste0(pre,k)]];u<-as.numeric(scale(qr.resid(qr(z),rank(x))))
 many(outcomes,function(g){
  y<-if(is.null(alt))d[[paste0(pre,g)]]else alt[[g]]
  v<-as.numeric(scale(qr.resid(qr(z),rank(y))))
  data.frame(cohort=d$cohort[1],predictor=k,outcome=g,n=nrow(d),rho=cor(x,y,method="spearman"),robust(v,cbind(1,u,z[,-1,drop=FALSE])))
 })
}
brainAD<-adjust(byco(prim,assoc));brainExt<-adjust(byco(hi,assoc))
pn("06_AD_partial_rank",brainAD);pn("07_SEA_partial_rank",brainExt);pn("08_Control_partial_rank",adjust(byco(ctl,assoc)))
pn("09_Component_associations",adjust(many(c("logS","logD","HAAO","QPRT"),function(k)byco(paired,function(d)assoc(d,k=k)))))
pn("10_Within_state",adjust(many(c("T_","H_"),function(st)cbind(state=st,byco(paired,function(d)assoc(d,pre=st)))) ))
pn("11_Alternative_indices",adjust(many(c("B01","B5","Beq"),function(k)byco(paired,function(d)assoc(d,k=k)))))
pn("12_Reference",adjust(byco(paired,function(d)assoc(d,"Reference"))))
pn("13_Depth_and_yield",adjust(byco(paired,function(d)assoc(d,extra=TRUE))))
halves<-lapply(1:2,function(j){
 d<-states(h[h$half==j,])
 z<-rbind(pair(subset(d,cohort%in%core),cut=1),pair(subset(d,!cohort%in%core),"Micro-PVM_3-SEAAD","Micro-PVM_2",1))
 z[match(paired$id,z$id),]
})
stopifnot(identical(halves[[1]]$id,paired$id),all(halves[[1]]$T_n+halves[[2]]$T_n==paired$T_n))
pn("14_Cross_half",byco(paired,function(d){
 i<-match(d$id,paired$id)
 fun<-function(k){w<-d;w$B<-halves[[k]]$B[i];assoc(w,alt=halves[[3-k]][i,])$beta}
 a<-fun(1);b<-fun(2)
 data.frame(cohort=d$cohort[1],outcome=fn,n=nrow(d),A_to_B=a,B_to_A=b,avg=(a+b)/2)
}))
pn("15_Omit_one_marker",many(M,function(n)many(modules[[n]],function(k){
 L<-modules;L[[n]]<-setdiff(L[[n]],k)
 h1<-function(pre){
  v<-paired[paste0(pre,panall)];names(v)<-panall
  rowMeans(log2(v[L[[n]]]+1))
 }
 d<-paired;d[[n]]<-h1("T_")-h1("H_")
 cbind(removed=k,byco(d,function(z)assoc(z,n)))
})))
pn("16_Interaction",adjust(byco(clin,function(d){
 Z<-covX(d);b<-as.numeric(scale(d$B));a<-as.numeric(d$diagnosis==ad)
 many(fn,function(g)data.frame(cohort=d$cohort[1],outcome=g,n=nrow(d),robust(d[[g]],cbind(1,b*a,a,b,d$yrs,as.numeric(d$sex=="female"),Z[,-1]))))
})))
pn("17_Means_at_thresholds",many(c(10,20,50),function(j)cbind(cut=j,dual(byco(pair(subset(mainset,diagnosis==ad),cut=j),function(d)stat13(d,c("B",fn)))))))
pn("18_Program_members",dual(byco(paired,function(d)stat13(d,panall))))



# ----- 04  sorting -----
# Each assay uses its own reported scale. No comparisons of the absolute index across studies.
exp14<-scores(rd("Experiments.csv"))
meas<-c("B","HAAO","QPRT","NAMPT","D",fn,"B01","B5","Beq","logS","logD")
stopifnot(all(is.finite(as.matrix(exp14[meas]))))
pn("19_Experimental_samples",exp14)
pn("20_Experimental_coverage",grp(exp14,"study",function(d)many(c(genes,panall),function(k){
 x<-d[[k]];data.frame(study=d$study[1],metric=k,n=nrow(d),observed=sum(!is.na(x)),positive=sum(x>0,na.rm=TRUE),min=min(x),max=max(x))
})))
# All label allocations with fixed numbers per stratum. For small studies no normal approximation is required.
alloc<-function(x,n1){
 n<-length(x);s<-colSums(matrix(x[combn(n,n1)],n1))
 s/n1-(sum(x)-s)/(n-n1)
}
permP<-function(v,obs)mean(abs(v)>=abs(obs)-1e-10)
twogr<-function(y,z){
 a<-y[z];b<-y[!z];eff<-mean(a)-mean(b);u<-var(a)/length(a);v<-var(b)/length(b)
 df<-(u+v)^2/(u^2/(length(a)-1)+v^2/(length(b)-1))
 ci<-if(is.finite(df))eff+c(-1,1)*qt(.975,df)*sqrt(u+v)else c(NA,NA)
 data.frame(n1=length(a),n0=length(b),mean1=mean(a),mean0=mean(b),effect=eff,lo=ci[1],hi=ci[2],
 p=permP(alloc(y,sum(z)),eff),welch=if(is.finite(df))2*stats::pt(-abs(eff)/sqrt(u+v),df)else NA_real_)
}
acute<-subset(exp14,study=="GSE205803")
xo<-subset(exp14,study=="GSE165306")
x2<-subset(exp14,study=="GSE229418")
twoage<-function(d)grp(d,"age",function(a)cbind(age=a$age[1],many(meas,function(k)data.frame(metric=k,twogr(a[[k]],a$group=="positive")))))
pn("21_Acute_age",adjust(twoage(acute)))
strat<-many(meas,function(k){
 d<-acute;z<-d$group=="positive";x<-d[[k]]
 e<-tapply(x,list(d$age,d$group),mean);ev<-e[,"positive"]-e[,"negative"];delta<-mean(ev)
 dist<-lapply(split(x,d$age),alloc,4)
 W<-unlist(tapply(x,list(d$age,d$group),var))/4;df<-sum(W)^2/sum(W^2/3)
 se<-sqrt(sum(W));inter<-unname(ev["Old"]-ev["Young"])
 data.frame(study="GSE205803",metric=k,n1=sum(z),n0=sum(!z),effect=delta,lo=delta-qt(.975,df)*se/2,hi=delta+qt(.975,df)*se/2,
 p=permP(outer(dist[[1]],dist[[2]],"+")/2,delta),interaction=inter,p_int=2*stats::pt(-abs(inter/se),df))
})
pn("22_Acute_pooled",adjust(adjust(strat),"p_int","q_int"))
# Same marginal n in each age and sex group, but uneven run frequencies in the 5xFAD plaque data.
jointX<-function(extra=TRUE){
 d<-xo;d$pos<-as.numeric(d$group=="positive")
 X<-if(extra)model.matrix(~pos+factor(age)+sex+factor(batch),d)else model.matrix(~pos+factor(age)+sex,d)
 many(meas,function(k)data.frame(study="GSE165306",metric=k,n1=sum(d$pos),n0=sum(!d$pos),robust(d[[k]],X)))
}
xoFit<-jointX()
pn("23_XO4_run_adjusted",adjust(xoFit))
pn("24_XO4_without_run",adjust(jointX(FALSE)))
pn("25_XO4_age",adjust(twoage(xo)))
x2fit<-many(meas,function(k)data.frame(study="GSE229418",metric=k,twogr(x2[[k]],x2$group=="positive")))
pn("26_XO4_logRPKM",adjust(x2fit))
small<-function(z,k="effect"){
 ans<-z[c("study","metric","n1","n0","lo","hi","p")];ans$effect<-z[[k]];ans
}
allAssays<-rbind(small(strat),small(xoFit,"beta"),small(x2fit))
sortB<-adjust(subset(allAssays,metric=="B"),"p","holm","holm")
pn("27_Cargo_branch_tests",sortB)
pn("28_Cargo_secondary",adjust(subset(allAssays,metric!="B")))
# Pairing identifiers for the acute pools are not supplied. Enumerate all 24 x 24 possible within-age pairings.
perms<-as.matrix(expand.grid(rep(list(1:4),4)));perms<-perms[apply(perms,1,nu)==4,,drop=FALSE]
pairedCheck<-many(meas,function(k){
 vals<-lapply(split(acute,acute$age),function(d){
  a<-d[[k]][d$group=="positive"];b<-d[[k]][d$group=="negative"]
  t(apply(perms,1,function(o)a-b[o]))
 })
 ii<-expand.grid(i=1:24,j=1:24);mat<-cbind(vals[[1]][ii$i,],vals[[2]][ii$j,])
 pval<-apply(mat,1,function(d)2*stats::pt(-abs(mean(d)/sd(d)*sqrt(8)),7))
 data.frame(metric=k,combinations=nrow(mat),effect_min=min(rowMeans(mat)),effect_max=max(rowMeans(mat)),positive_min=min(rowSums(mat>0)),positive_max=max(rowSums(mat>0)),minP=min(pval),maxP=max(pval))
})
pn("29_Acute_possible_pairings",pairedCheck)
pn("30_Perturbation_RNA",adjust(grp(subset(exp14,study%in%c("GSE290755_RNA","GSE290755_RPF","GSE331306")),"study",function(d){
 many(c(meas,if(d$study[1]=="GSE331306")c("PECAM1","MME")else "ARID5A"),function(k)data.frame(study=d$study[1],metric=k,twogr(d[[k]],d$group%in%c("KD","sg2"))))
})))
pn("31_Cargo_loo",grp(subset(exp14,group%in%c("negative","positive")),"study",function(d){
 many(c("B","HAAO","QPRT","NAMPT","D"),function(k){
  x<-d[[k]];z<-d$group=="positive";loo<-sapply(seq_len(nrow(d)),function(j)mean(x[z&seq_along(x)!=j])-mean(x[!z&seq_along(x)!=j]))
  data.frame(study=d$study[1],metric=k,raw=mean(x[z])-mean(x[!z]),loo_lo=min(loo),loo_hi=max(loo))
 })
}))



# ----- 05  kinetics -----
# For each published replicate trajectory, take ONE summary per endpoint.
func<-rd("Functional.csv");pn("32_Source_values",func)
stopifnot(nrow(func)==648)
area<-function(t,y)sum(diff(t)*(head(y,-1)+tail(y,-1))/2)/diff(range(t))
curves<-subset(func,assay%in%c("pHrodo","DQ_BSA","Imaging","ELISA"))
long<-grp(curves,c("study","group","assay","rep"),function(d){
 d<-d[order(d$hour),];t<-d$hour;y<-d$value
 stopifnot(t[1]==0,all(diff(t)>0))
 d$traced<-if(d$study[1]=="CD31")y/y[1] else y
 d
})
pn("33_Trace_values",long)
tr<-grp(long,c("study","group","assay","rep"),function(d){
 t<-d$hour;y<-d$value;z<-d$traced
 data.frame(d[1,c("study","assay","group","rep")],initial=y[1],endpoint=tail(y,1),end_norm=tail(z,1),mean_AUC=area(t,z),raw_AUC=area(t,y),shift_AUC=area(t,y)-y[1],final_hour=max(t))
})
pn("34_Replicate_summaries",tr)
pdat<-function(a,nm,v){
 data.frame(a[c("study","assay","group","rep")],endpoint=nm,value=a[[v]])
}
fdat<-rbind(pdat(tr,"AUC","mean_AUC"),pdat(tr,"final","end_norm"),pdat(subset(tr,study=="CD31"),"postwash","initial"),
 pdat(subset(tr,study=="CD31"),"unscaled_final","endpoint"),pdat(subset(tr,study=="CD31"),"raw_AUC","raw_AUC"),
 pdat(subset(tr,study!="CD31"),"change_AUC","shift_AUC"),pdat(subset(func,!assay%in%unique(curves$assay)),"flow_or_activity","value"))
summfunc<-function(d){
 baseline<-intersect(c("WT","NT","T66M_NT"),unique(d$group));stopifnot(length(baseline)==1)
 many(setdiff(unique(d$group),baseline),function(g){
  s<-subset(d,group%in%c(baseline,g));z<-s$group==g
  res<-twogr(s$value,z);rt<-res$mean1/res$mean0
  data.frame(s[1,c("study","assay","endpoint")],ref=baseline,contrast=g,res,ratio=rt,pct=100*(rt-1))
 })
}
funres<-grp(fdat,c("study","assay","endpoint"),summfunc)
keyF<-subset(funres,endpoint=="AUC")
keyF<-adjust(keyF,"p","Holm","holm")
pn("35_Main_AUC",keyF)
pn("36_Additional_assays",adjust(subset(funres,endpoint!="AUC")))
pn("37_Time_means",grp(long,c("assay","group","hour"),function(d)data.frame(d[1,c("assay","group","hour")],n=nrow(d),mean=mean(d$traced),sd=sd(d$traced),se=sd(d$traced)/sqrt(nrow(d)))))
# Cross-assay comparisons of relative effect size, without pairing independent wells.
pn("38_ARID_relative_response",many(c("sg2","sg3"),function(g){
 d<-subset(keyF,contrast==g);x<-d$ratio[d$assay=="DQ_BSA"];y<-d$ratio[d$assay=="pHrodo"]
 data.frame(guide=g,DQ_AUC_ratio=x,pHrodo_AUC_ratio=y,percentage_point_difference=100*(x-y),ratio_of_ratios=x/y)
}))
pn("39_CD31_sensitivity",grp(subset(tr,study=="CD31"),"assay",function(d){
 many(c("mean_AUC","end_norm","initial"),function(k){
  u<-d[d$group=="KD",];v<-d[d$group=="WT",]
  delta<-u[[k]]-v[[k]][match(u$rep,v$rep)]
  signs<-as.matrix(expand.grid(rep(list(c(-1,1)),length(delta))))
  data.frame(assay=d$assay[1],metric=k,n=length(delta),effect=mean(delta),min=min(delta),max=max(delta),signflip=permP(drop(signs%*%delta)/length(delta),mean(delta)))
 })
}))



# ----- 06  lines -----
# Untreated human iMGLs. The cargo is neuronal material, not an amyloid peptide.
raw14<-rd("iMGL.csv")
stopifnot(sum(raw14$cells)==862274,sum(raw14$lib)==7721525195,all(raw14[genes]>=0))
pn("40_Line_celltype_counts",raw14)
toLine<-function(x){
 x$key<-paste(x$line,x$pool,sep="@");z<-x[!duplicated(x$key),c("key","line","pool")]
 nm<-c("lib","cells",genes,panall)
 z[nm]<-rowsum(as.matrix(x[nm]),x$key,reorder=FALSE)
 z$meanUMI<-z$lib/z$cells
 z[c(genes,panall)]<-z[c(genes,panall)]*1e6/z$lib
 scores(z)
}
pop14<-toLine(raw14);dam14<-toLine(subset(raw14,subset=="Disease"))
pn("41_Line_expression",pop14)
well<-function(n){
 x<-rd(paste0(n,".csv"));x<-subset(x,treatment=="untreated"&line!="sh5y5y")
 stopifnot(!anyNA(x[c("line","donor","sex","pool","scaled_log_fraction")]),!anyDuplicated(paste(x$line,x$pool,x$well)))
 grp(x,c("line","pool"),function(v){
  stopifnot(nu(v$donor)==1,nu(v$sex)==1)
  u<-v[1,c("pool","line","donor","sex")];u$key<-paste(u$line,u$pool,sep="@")
  u$wells<-nrow(v);u$Y<-mean(v$scaled_log_fraction);u$abundance<-mean(v$prop_unadjusted_min_value)
  u$phenotype<-n;u
 })
}
wells<-many(c("Phag","Migration"),well)
link<-function(pop){
 d<-wells;z<-match(d$key,pop$key)
 d<-cbind(d,pop[z,setdiff(names(pop),c("line","pool","key"))])
 d$eligible<-!is.na(z)&d$cells>=100&d$wells>=2
 d
}
linked<-link(pop14);ln0<-subset(linked,eligible);lp<-subset(ln0,phenotype=="Phag")
pn("42_Line_linkage",linked)
summary14<-function(d){
 many(c("recorded","linked","eligible"),function(j){
  a<-switch(j,recorded=d,linked=subset(d,!is.na(cells)),eligible=subset(d,eligible))
  data.frame(phenotype=d$phenotype[1],step=j,records=nrow(a),wells=sum(a$wells),pools=nu(a$pool),lines=nu(a$line),donors=nu(a$donor),cells=sum(a$cells,na.rm=TRUE))
 })
}
pn("43_Line_flow",grp(linked,"phenotype",summary14))
# Replicate wells averaged within line and pool. Weighted CR1 with donor as cluster.
lw<-function(d)1/as.numeric(table(d$donor)[d$donor])
lmfit14<-function(d,k="B",setting="main",resid=FALSE){
 w<-if(setting=="equal_records")rep(1,nrow(d))else lw(d)
 st<-function(x){x<-x-weighted.mean(x,w);x/sqrt(weighted.mean(x^2,w))}
 x<-d[[k]];y<-d$Y
 if(setting=="rank"){x<-rank(x);y<-rank(y)}
 Z<-model.matrix(~factor(pool)+sex+log(abundance),d)
 if(setting=="depth")Z<-cbind(Z,log(d$meanUMI),log(d$cells))
 if(setting=="no_abundance")Z<-model.matrix(~factor(pool)+sex,d)
 if(setting=="mutual")Z<-cbind(Z,st(d[[if(k=="logD")"logS"else"logD"]]))
 if(setting=="programs")Z<-cbind(Z,as.matrix(d[M]))
 if(setting%in%c("technical","composition","joint"))Z<-cbind(Z,d$prolif,d$CAM)
 if(setting%in%c("technical","joint"))Z<-cbind(Z,log(d$meanUMI),log(d$cells),d$Reference)
 if(setting=="joint"&&k%in%c(genes,"logS"))Z<-cbind(Z,as.matrix(d[setdiff(genes,if(k=="logS")"NAMPT"else k)]))
 X<-cbind(st(x),Z);y<-st(y)
 if(resid){
  h<-function(v)lm.wfit(Z,v,w)$residuals
  return(data.frame(d[c("donor","line","pool","phenotype")],x=h(X[,1]),y=h(y),weight=w))
 }
 n<-nrow(d);m<-nu(d$donor);u<-ncol(X);stopifnot(qr(X)$rank==u)
 V<-solve(crossprod(X,w*X));b<-drop(V%*%crossprod(X,w*y))
 influence<-rowsum(w*X*drop(y-X%*%b),d$donor)
 se<-sqrt(sum((influence%*%V[,1])^2)*m/(m-1)*(n-1)/(n-u))
 t<-qt(.975,m-1);p<-2*stats::pt(-abs(b[1]/se),m-1)
 data.frame(phenotype=d$phenotype[1],predictor=k,model=setting,records=n,donors=m,beta=b[1],se=se,lo=b[1]-se*t,hi=b[1]+se*t,p=p)
}
lf<-function(d,k="B",s="main")grp(d,"phenotype",function(z)many(k,function(g)lmfit14(z,g,s)))
linePrimary<-lf(ln0);pn("44_Line_primary",adjust(linePrimary,"p","Holm","holm"))
lineOther<-adjust(lf(ln0,c("logD","logS","HAAO","QPRT",fn,"Reference")))
pn("45_Line_other",lineOther)
pn("46_Line_two_components",adjust(lf(ln0,c("logD","logS"),"mutual")))
pn("47_Line_sensitivity",adjust(rbind(many(c("equal_records","no_abundance","depth","rank","programs"),function(s)lf(ln0,"B",s)),lf(ln0,c("B01","B5","Beq")))))
pn("48_Line_filters",adjust(many(c("all_50","all_200","one_well","DAM_100","one_record"),function(mode){
 z<-switch(mode,all_50=subset(linked,cells>=50&wells>=2),all_200=subset(linked,cells>=200&wells>=2),
 one_well=subset(linked,cells>=100),DAM_100=subset(link(dam14),eligible),
 one_record=grp(ln0,c("phenotype","donor"),function(v)v[which.max(v$cells),]))
 cbind(filter=mode,lf(z))
})))
pn("49_Line_plot",grp(ln0,"phenotype",function(z)lmfit14(z,resid=TRUE)))
pn("50_Line_omit_pool",grp(ln0,"phenotype",function(z)many(sort(unique(z$pool)),function(g)cbind(excluded=g,lmfit14(z[z$pool!=g,])))))
pn("51_Line_zeros",grp(ln0,"phenotype",function(d)many(genes,function(g)data.frame(phenotype=d$phenotype[1],gene=g,n=nrow(d),zeros=sum(d[[g]]==0),median=median(d[[g]])))))
pn("52_Line_by_pool",grp(ln0,c("phenotype","pool"),function(d)data.frame(phenotype=d$phenotype[1],pool=d$pool[1],n=nrow(d),donors=nu(d$donor),mean_B=mean(d$B),mean_Y=mean(d$Y),rho=if(nrow(d)>=5)cor(d$B,d$Y,method="spearman")else NA)))

# Additional checks motivated by a reference-program association. Exploratory, never replace the primary index.
components<-c("B","Beq","HAAO","QPRT","NAMPT","logS")
diagnose<-function(d){
 rr<-raw14;rr$key<-paste(rr$line,rr$pool,sep="@")
 for(m in c("Proliferating","CNS-associated")){
  a<-rr[rr$subset==m,]
  q<-a$cells[match(d$key,a$key)];q[is.na(q)]<-0
  d[[if(m=="Proliferating")"prolif"else"CAM"]]<-q/d$cells
 }
 d
}
more<-diagnose(ln0)
pn("53_Extra_covariates",adjust(grp(more,"phenotype",function(d)many(c("depth","composition","technical","joint"),function(s)many(components,function(k)lmfit14(d,k,s)))) ))
pn("54_Component_omit_pool",grp(more,"phenotype",function(d)many(sort(unique(d$pool)),function(g)cbind(excluded=g,many(components,function(k)lmfit14(d[d$pool!=g,],k))))))
pn("55_Pool_inference",adjust(grp(more,"phenotype",function(d)many(components,function(k){
 z<-lmfit14(d,k,resid=TRUE)
 b<-sum(z$x*z$y*z$weight)/sum(z$weight*z$x^2);n<-nrow(z);G<-nu(z$pool);Kp<-G+3
 u<-z$weight*z$x*(z$y-z$x*b)
 se<-sqrt(sum(tapply(u,z$pool,sum)^2)*G/(G-1)*(n-1)/(n-Kp))/sum(z$weight*z$x^2)
 data.frame(phenotype=d$phenotype[1],predictor=k,pools=G,beta=b,se=se,lo=b-qt(.975,G-1)*se,hi=b+qt(.975,G-1)*se,p=2*stats::pt(-abs(b/se),G-1))
}))))
pn("56_Independent_plots",grp(more,"phenotype",function(d)many(c("HAAO","QPRT","NAMPT","B","Beq"),function(k)cbind(predictor=k,lmfit14(d,k,resid=TRUE)))))
pn("57_Panel_weight",grp(more,"phenotype",function(d){
 q<-d$QPRT/(2*d$D)
 data.frame(phenotype=d$phenotype[1],n=nrow(d),median=median(q),lower=quantile(q,.25),upper=quantile(q,.75))
}))
pn("58_Distribution_check",adjust(grp(more,"phenotype",function(d)many(components,function(k){
 z<-lmfit14(d,k,resid=TRUE)
 u<-aggregate(cbind(x,y)~donor,z,mean)
 m<-cor.test(u$x,u$y,method="spearman",exact=FALSE)
 data.frame(phenotype=d$phenotype[1],predictor=k,donors=nrow(u),rho=unname(m$estimate),p=m$p.value)
}))))



# ----- 07  plots -----



# Vector PDF and print-quality PNG. Charted points come from output tables only.
ink<-"#153044";muted<-"#4A6474";teal<-"#00796E";blue<-"#356594";rust<-"#BB4B2D";purple<-"#745383"
faint<-"#DFE8EB";paper<-"#F4F8F9"
tx<-function(x,y,s,sz=11,col=ink,adj=.5,font=1) grid::grid.text(s,x/100,y/100,just=c(adj,.5),gp=grid::gpar(col=col,fontsize=sz,fontface=font,fontfamily="sans"))
boxg<-function(x,y,w,h,c)grid::grid.rect(x/100,y/100,w/100,h/100,gp=grid::gpar(fill=c,col=NA))
ln<-function(x,y,b=x,t=y,col=faint,lwd=1,lty=1)grid::grid.segments(x/100,y/100,b/100,t/100,gp=grid::gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
dot<-function(x,y,c,r=1.3,fill=c)grid::grid.circle(x/100,y/100,r=grid::unit(r,"mm"),gp=grid::gpar(col=c,fill=fill,lwd=1))
mark<-function(x,y,a,s){tx(x,y,a,18,teal,0,2);tx(x+2.6,y,s,14.7,ink,0,2)}
figOut<-function(dir,nm,fun,W=10.2,H=9.635){
 dir.create(dir,showWarnings=FALSE,recursive=TRUE)
 for(dev in c("pdf","png")){
   where<-file.path(dir,paste0(nm,".",dev))
   if(dev=="pdf"){
     if(capabilities("cairo"))grDevices::cairo_pdf(where,W,H) else grDevices::pdf(where,W,H,useDingbats=FALSE)
   }else grDevices::png(where,width=W,height=H,units="in",res=360,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
   tryCatch({grid::grid.newpage();fun()},finally=grDevices::dev.off())
 }
}
fmt<-function(x,k=3)sprintf(paste0("%+.",k,"f"),x)
pp<-function(x)ifelse(is.na(x),"--",ifelse(x<.001,formatC(x,format="e",digits=1),sprintf("%.3f",x)))
xx<-function(a,b,l,h)function(x) a+(x-l)/(h-l)*(b-a)
dive<-function(z,width=.6){
 pal<-grDevices::colorRampPalette(c("#AD3E26","#DF8C65","#FAE2D8","#FCFCFA","#CDE9E5","#53AB9E","#006358"))(201)
 pal[pmax(1,pmin(201,101+round(z/width*100)))]
}
pt<-function(x,y,col,r=.75,pch=16){
 grid::grid.points(x/100,y/100,default.units="npc",pch=pch,size=grid::unit(r*2.55,"mm"),gp=grid::gpar(col=col,fill=col,lwd=1))
}
curve1<-function(x,y,col,w=1.5){
 grid::grid.lines(x/100,y/100,gp=grid::gpar(col=col,lwd=w))
}
# Forest intervals are reserved for the scale on which they were estimated.
faint2<-"#C6D7DA";pale<-"#91B8C7";amber<-"#DBA33F"
lineH<-function(y)ln(1,y,99,y,faint2,1.05)
tile<-function(x,y,w,h,r,limit=.3,dig=2){
 boxg(x,y,w,h,dive(r,limit));tx(x,y,if(round(r,dig)==0)sprintf(paste0("%.",dig,"f"),0)else fmt(r,dig),10.6,if(abs(r)>.66*limit)"white"else ink,.5,2)
}
alpha1<-function(x,a=.6)grDevices::adjustcolor(x,alpha.f=a)
codeq<-function(v)ifelse(v<1e-4,formatC(v,format="e",digits=1),sprintf("%.4f",v))
axis1<-function(f,t,b,cuts){
 for(k in cuts){ln(f(k),b,f(k),t,if(k==0)muted else faint,1,if(k==0)2 else 1);tx(f(k),b-1.55,sprintf("%.1f",k),10,muted)}
}


key10<-function(x,y,a,c){pt(x+.6,y,c,1);tx(x+1.9,y,a,10.5,muted,0)}




# ----- 08  f1 -----
# Functional assays. Fine lines are individual replicates; bold lines are raw group means.
fA<-function(){
 labs<-c("Aβ–pHrodo signal","DQ-BSA proteolysis","Cellular Aβ by imaging","Cellular Aβ by ELISA")
 measA<-c("pHrodo","DQ_BSA","Imaging","ELISA")
 cols<-c(NT=blue,sg2=rust,sg3=teal,WT=blue,KD=purple)
 identityA<-c(NT="Control",sg2="sg2",sg3="sg3",WT="WT",KD="CD31 KD")
 for(i in 1:4){
   sh<-if(i%%2==1)0 else 50;top<-if(i<=2)97.7 else 62.5
   d<-long[long$assay==measA[i],];g<-if(i<=2)c("NT","sg2","sg3")else c("WT","KD")
   mark(sh+1,top,letters[i],labs[i])
   unit<-c(1e3,1e6,1,1)[i];yb<-top-27.45
   tx(sh+1.6,top-4,if(i<=2)"ARID5A"else"CD31",10.8,muted,0,2)
   for(j in seq_along(g))key10(sh+c(14,27,37)[j],top-4,identityA[g[j]],cols[g[j]])
   ticks<-list(c(0,35,70,105,140),seq(0,2,.5),seq(0,1.5,.5),seq(0,1.5,.5))[[i]]
   X<-xx(sh+8,sh+47.8,0,max(d$hour));Y<-xx(yb,top-7.25,0,max(ticks))
   for(k in ticks){
    ln(sh+8,Y(k),sh+47.8,Y(k),if(k==0)muted else faint);tx(sh+7,Y(k),k,10,muted,1)
   }
   for(k in if(i<=2)seq(0,24,6)else seq(0,9,3))tx(X(k),yb-1.8,k,10.5,muted)
   grid::grid.text(c("Signal (×10³)","Signal (×10⁶)","Fraction of 0 h","Fraction of 0 h")[i],(sh+1.8)/100,(yb+10.8)/100,rot=90,gp=grid::gpar(col=ink,fontsize=10.9,fontface=2))
   for(k in g){
    v<-d[d$group==k,]
    for(r in unique(v$rep)){
      w<-v[v$rep==r,];curve1(X(w$hour),Y(w$traced/unit),alpha1(cols[k],.24),1.05)
    }
   }
   for(k in g){
    v<-d[d$group==k,];w<-aggregate(traced~hour,v,mean)
    curve1(X(w$hour),Y(w$traced/unit),cols[k],2.5)
    sel<-w$hour%%(if(i==2)4 else 3)==0
    pt(X(w$hour[sel]),Y(w$traced[sel]/unit),cols[k],.89)
   }
   tx(sh+28,yb-4.0,if(i<=2)"Time after Aβ exposure (h)"else"Time after washout (h)",10.8,ink,.5,2)
 }
 lineH(64.4);lineH(28);ln(50,29,50,99)
 mark(1,25.5,"e","Area under the curve relative to control")
 tx(98.4,25.5,"Six comparisons",10.8,muted,1)
 tx(1.6,21.6,"Readout",10.9,ink,0,2);tx(24,21.6,"Group",10.9,ink,.5,2)
 tx(52,21.6,"Difference in mean AUC (%)",10.9,ink,.5,2)
 tx(81,21.6,"Change",10.8,ink,.5,2);tx(94,21.6,"Holm P",10.8,ink,.5,2)
 X<-xx(33,73,-90,90)
 for(k in seq(-80,80,40)){ln(X(k),3.55,X(k),19.8,if(k==0)muted else faint,1.1,if(k==0)2 else 1);tx(X(k),1.7,k,9.9,muted)}
 k<-keyF[order(match(keyF$assay,measA)),]
 for(j in 1:nrow(k)){
  a<-k[j,];y<-20.8-j*2.7;cc<-cols[a$contrast]
  tx(1.6,y,c("Aβ–pHrodo","DQ-BSA","Aβ imaging","Aβ ELISA")[match(a$assay,measA)],10.6,ink,0)
  tx(24,y,identityA[a$contrast],10.4,cc,.5,2)
  ln(X(0),y,X(a$pct),y,cc,2.7);dot(X(a$pct),y,cc,1)
  tx(81,y,paste0(fmt(a$pct,1),"%"),10.7,cc,.5,2);tx(94,y,pp(a$Holm),10.8,muted)
 }
}
figOut(Figs,"Figure_1_Function",fA)


# ----- 09  f2 -----
fB<-function(){
 mark(1,97.6,"a","Transcriptional programs in paired human brain samples")
 tx(1.5,93.5,"Mean state difference",11.4,muted,0,2)
 tx(52,93.5,"Partial rank correlation with the change in B",11.4,muted,0,2)
 labs<-c("FreshMG","PsychAD","SEA-AD DLPFC","SEA-AD MTG");gr<-c("Fresh","Frozen","DLPFC","MTG")
 for(j in 1:2){
  x<-if(j==1)c(20.5,29,37.5,46)else c(57,69,81,93)
  for(k in 1:4)tx(x[k],89.7,c("Rec.","Prot.","Acid.","Gap")[k],10.6,ink,.5,2)
  d<-if(j==1)rbind(outRead(3),outRead(4))else rbind(brainAD,brainExt)
  if(j==2)d$metric<-d$outcome
  for(i in 1:4){
   y<-90.1-4*i
   if(j==1)tx(1.5,y,labs[i],10.6,ink,0,2)
   for(k in 1:4){
    p<-d[d$metric==fn[k]&d$cohort==gr[i],]
    v<-if(j==1)p$avg else p$beta;col<-if(v<0)blue else teal
    if(j==1){
      boxg(x[k],y,8.12,3.65,alpha1(col,.08+.8*min(1,abs(v)/.6)))
      tx(x[k],y,paste0(fmt(v,2),if(p$q<.05)"*"else""),10.4,if(abs(v)>.365)"white"else ink,.5,2)
    }else{
      dot(x[k]-3.35,y,col,0.35+abs(v)*5,alpha1(col,.52))
      tx(x[k]+1,y,fmt(v,2),10.6,ink)
    }
   }
  }
 }
 tx(1.5,70.3,"Rec., recognition     Prot., proteases     Acid., acidification     * BH q < 0.05",10.1,muted,0)
 tx(98.6,70.3,"No correlation passed FDR control",10.1,muted,1)
 lineH(68.3)
 mark(1,65.7,"b","Amyloid-positive versus negative microglia")
 tx(98.4,65.7,"Mouse studies",10.6,muted,1,2)
 x<-c(35,46,57,68,79,92)
 for(j in 1:6)tx(x[j],61.5,c("HAAO","QPRT","NAMPT","Prot.","B","Holm P (B)")[j],10.7,ink,.5,2)
 tx(1.5,61.5,"Source",10.7,ink,0,2);tx(23,61.5,"n+ / n−",10.7,ink,.5,2)
 for(j in 1:3){
   y<-61.9-j*4.05
   v<-allAssays[allAssays$study==sortB$study[j],];z<-v$effect[match(c(genes,"Proteases","B"),v$metric)]
   tx(1.5,y,sortB$study[j],11,ink,0,2);tx(23,y,paste(sortB$n1[j],"/",sortB$n0[j]),10.7,muted)
   for(k in 1:5){
    co<-if(z[k]>0)teal else blue
    boxg(x[k],y,10.6,3.62,alpha1(co,.115));tx(x[k],y,fmt(z[k],2),10.9,co,.5,2)
   }
   tx(x[6],y,pp(sortB$holm[j]),10.8,ink)
 }
 tx(1.5,46.4,"Within-study differences. Expression units vary by study. B is a log₂ ratio.",10.4,muted,0)
 lineH(44.3)
 mark(1,41.7,"c","Neuronal cargo in human iMGLs")
 mark(51.5,41.7,"d","Sensitivity to covariate adjustment")
 tx(1.5,37.6,"165 donors   /   219 line–pool observations",10.7,muted,0)
 key10(52.5,37.6,"Primary model",teal);key10(74,37.6,"Extended model",rust)
 X<-xx(8.4,47,-1.1,1.2);Y<-xx(8.4,34.6,-2.4,4)
 for(k in -2:4){
  ln(X(-1.1),Y(k),X(1.2),Y(k),if(k==0)muted else faint,1,if(k==0)2 else 1)
  tx(7.2,Y(k),k,10.2,muted,1)
 }
 for(k in seq(-1,1,.5)){
  ln(X(k),8.4,X(k),34.6,if(k==0)muted else faint,1,if(k==0)2 else 1)
  tx(X(k),6.5,k,10.3,muted)
 }
 d<-subset(outRead(49),phenotype=="Phag");b<-linePrimary$beta[linePrimary$phenotype=="Phag"]
 pt(X(d$x),Y(d$y),alpha1(blue,.51),1.03)
 ln(X(-1.1),Y(-1.1*b),X(1.2),Y(1.2*b),teal,2.3)
 tx(9.6,32.4,paste("β =",fmt(b,3)),11.5,teal,0,2)
 grid::grid.text("Adjusted phagocytosis score",.024,.218,rot=90,gp=grid::gpar(col=ink,fontsize=11.2,fontface=2))
 tx(28,3.2,"Adjusted branch index B",11.3,ink,.5,2)
 ln(49.6,1,49.6,43)
 X<-xx(66,98,-.65,1.35)
 for(k in seq(-.5,1,.5)){
  ln(X(k),8.4,X(k),34.6,if(k==0)ink else faint,1,if(k==0)2 else 1)
  tx(X(k),6.5,k,10.4,muted)
 }
 for(j in 1:5){
   nm<-c("B","Beq","HAAO","QPRT","logS")[j];yy<-37-j*5.28
   tx(52,yy,c("B","B (equal log)","HAAO","QPRT","log NAMPT")[j],10.5,ink,0,2)
   dd<-outRead(c(44,47,45,45,45)[j]);dd<-dd[dd$phenotype=="Phag"&dd$predictor==nm&dd$model=="main",]
   tt<-outRead(53);tt<-tt[tt$predictor==nm&tt$phenotype=="Phag"&tt$model=="technical",]
   for(r in 1:2){
    u<-if(r==1)dd else tt;cl<-if(r==1)teal else rust;yt<-yy+c(.87,-.87)[r]
    ln(X(u$lo),yt,X(u$hi),yt,cl,2.05);dot(X(u$beta),yt,cl,1.06)
   }
 }
 tx(82,3.2,"Standardized β and 95% CI",11.3,ink,.5,2)
}
figOut(Figs,"Figure_2_Cargo",fB)

    # Portable ZIP writer for DOCX and a complete rerun archive. The R
    # gzfile connection supplies the raw DEFLATE block and CRC of each file.
    # This avoids an external zip executable, Rtools, Office or a network call.
    zip_files <- function(target,sources,member_names) {
       stopifnot(length(sources)==length(member_names),all(file.exists(sources)),
          !anyDuplicated(member_names),all(grepl("^[A-Za-z0-9_./\\[\\]-]+$",member_names,perl=TRUE)),
          !any(grepl("(^/|[.][.]/)",member_names)),sum(file.size(sources))<5e8)
       u16 <- function(q) as.raw(floor(q/c(1,256))%%256)
       u32 <- function(q) as.raw(floor(q/c(1,256,65536,16777216))%%256)
       scratch <- tempfile("deflate-")
       on.exit(unlink(scratch),add=TRUE)
       bytes <- function(p) readBin(p,"raw",as.integer(file.size(p)))
       localfiles <- entries <- vector("list",length(sources))
       pos <- 0
       dt <- as.POSIXlt(Sys.time())
       dosd <- (dt$year-80L)*512+(dt$mon+1L)*32+dt$mday
       dost <- dt$hour*2048+dt$min*32+floor(dt$sec/2)
       for(i in seq_along(sources)) {
          nm <- charToRaw(member_names[i])
          conn <- gzfile(scratch,"wb",compression=6L)
          tryCatch(writeBin(bytes(sources[i]),conn),finally=close(conn))
          g <- bytes(scratch)
          n <- length(g)
          stopifnot(n>=18L,identical(g[1:4],as.raw(c(31,139,8,0))))
          crc <- g[(n-7):(n-4)]
          rawdef <- g[11:(n-8)]
          baseheader <- c(u16(20),u16(0),u16(8),u16(dost),u16(dosd),crc,u32(length(rawdef)),
                          u32(file.size(sources[i])),u16(length(nm)),u16(0))
          localfiles[[i]] <- c(as.raw(c(80,75,3,4)),baseheader,nm,rawdef)
          entries[[i]] <- c(as.raw(c(80,75,1,2)),u16(20),baseheader,u16(0),u16(0),u16(0),
                            u32(0),u32(pos),nm)
          pos <- pos+length(localfiles[[i]])
       }
       cd <- do.call(c,entries)
       end <- c(as.raw(c(80,75,5,6)),u16(0),u16(0),u16(length(entries)),u16(length(entries)),
                u32(length(cd)),u32(pos),u16(0))
       writeBin(c(do.call(c,localfiles),cd,end),target)
       test <- utils::unzip(target,list=TRUE)
       stopifnot(identical(test$Name,member_names),all(test$Length==file.size(sources)))
       invisible(target)
    }

 fresh<-tempfile("ref");dir.create(fresh);on.exit(unlink(fresh,recursive=TRUE),add=TRUE)
 rf<-file.path(I,"Reference.zip");ids<-utils::unzip(rf,list=TRUE)$Name
 stopifnot(length(ids)==58,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
 utils::unzip(rf,exdir=fresh)
 compare<-function(s){
   read1<-function(f)read.csv(f,check.names=FALSE,na.strings=c("","NA"))
   a<-read1(file.path(fresh,s));b<-read1(file.path(O,s))
   isTRUE(all.equal(a,b,tolerance=1e-7))
 }
 tests<-data.frame(file=ids,matches=vapply(ids,compare,logical(1)))
 put(tests,"Reference_comparison",audit)
 writeLines(capture.output(sessionInfo()),file.path(audit,"R_session.txt"))
 if(!all(tests$matches)){
    warning("At least one table differs. New numerical output retained. Frozen report text withheld. Check Audit.")
    return(invisible(out))
 }
 tmpd<-tempfile("word");dir.create(tmpd);on.exit(unlink(tmpd,recursive=TRUE),add=TRUE)
 utils::unzip(file.path(I,"Word.zip"),exdir=tmpd)
 medias<-file.path(tmpd,"word","media");dir.create(medias,showWarnings=FALSE)
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Function.png","Figure_2_Cargo.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_14_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_14_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_14_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 58 tables. Results written to ",out)
 invisible(out)
}
  main()
})
