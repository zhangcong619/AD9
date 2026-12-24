# AD9  |  R source only  |  A13
# Local input directory: AD9_Stage5_0_13/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_13.zip
# Archive SHA-256: 95107c5bb027b829e117b66ca77bc6528c6857757553e2f758ac6efcf37f4c1b
# Original R SHA-256: a06319550200af2679b8330823b9c4e34f1681c3d803827845931fbc0ff331b1
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 | Stage 5.0.13 | HAAO, QPRT and NAMPT in human microglial states
# source("E:/AD9/Stage5_0_13_AD9.R",encoding="UTF-8")
# Optional: set AD9_5013_MODE=full, AD9_PYTHON=..., AD9_5013_RAW=... to download and extract the public source matrices with the local optional Python reader. AD9_ROOT overrides the working directory.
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
 proj<-file.path(root,"AD9_Stage5_0_13")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="0fcc2556871c3c848f0b94ff256d502b")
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


# ----- 02  input -----
# Exact published labels. One row per half of each donor x state. Missing is never assigned a zero.
co<-c("Fresh","Frozen","MTG","DLPFC","GEO174","GEO243")
core<-co[1:2]; files<-paste0(co,".csv.gz")
extra<-c("Fresh","Frozen","MTG","DLPFC","GSE204702","GSE157827","GSE160936")
D<-I
mode13<-Sys.getenv("AD9_5013_MODE","offline");stopifnot(mode13%in%c("offline","full"))
if(mode13=="full"){
 py<-Sys.getenv("AD9_PYTHON","python");raw<-Sys.getenv("AD9_5013_RAW",file.path(proj,"RawCache"))
 dir.create(raw,showWarnings=FALSE,recursive=TRUE);dir.create(cache,recursive=TRUE)
 rc<-system2(py,shQuote(c("-B",file.path(I,"extract.py"),raw,cache)))
 if(rc!=0)stop("Source download/reader failed. Check cache, versions and Python dependencies.")
 eq<-function(n){
   a<-gzfile(file.path(cache,n),"rb");b<-gzfile(file.path(I,n),"rb");on.exit({close(a);close(b)})
   repeat{x<-readBin(a,"raw",1e6);y<-readBin(b,"raw",1e6)
     if(!identical(x,y))return(FALSE)
     if(!length(x))break}
   TRUE
 }
 ck<-c(files,paste0("Cells_",extra,".csv.gz"))
 ok<-data.frame(file=ck,match=vapply(ck,eq,logical(1)))
 put(ok,"Source_equivalence",audit);stopifnot(all(ok$match));D<-cache
}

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
set.seed(5013)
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
met<-c("n","lib",primary,"Bal01","Bal5","equal","countRatio","Sref","Dref",paste0("pct",genes))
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
pn("01_Source_coverage",grp(a,"cohort",function(d){
 many(genes,function(k)data.frame(cohort=d$cohort[1],gene=k,donors=nu(d$id),cells=sum(d$n),counts=sum(d[[k]]),positive=sum(d[[paste0("det_",k)]])))
}))
pn("02_State_data",A)
pn("03_Primary_pairs",clin)
pn("04_Eligibility",grp(mainset,c("cohort","diagnosis","bank"),function(d){
 data.frame(d[1,c("cohort","diagnosis","bank")],total=nu(d$id),n10=NROW(pair(d,cut=10)),n20=NROW(pair(d)),n50=NROW(pair(d,cut=50)))
}))


# ----- 03  contrast -----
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
both<-function(d){
 n<-nrow(d)
 p1<-function(x)if(n>=10&&sd(x)>0)stats::pt(mean(x)/sd(x)*sqrt(n),n-1)else NA_real_
 f<-function(X){
  # Evidence for fall in X and rise in NAMPT. Use the largest one-sided P value.
  a<-max(c(vapply(X,function(g)p1(d[[g]]),numeric(1)),p1(-d$NAMPT)))
  b<-max(c(vapply(X,function(g)p1(-d[[g]]),numeric(1)),p1(d$NAMPT)))
  data.frame(cohort=d$cohort[1],test=if(length(X)==1)"D vs S"else"H and Q vs S",n=n,
   D=mean(d$D),S=mean(d$NAMPT),HAAO=mean(d$HAAO),QPRT=mean(d$QPRT),B=mean(d$B),forward=a,reverse=b,p=min(1,2*min(a,b)))
 }
 rbind(f("D"),f(c("HAAO","QPRT")))
}
joint<-function(d){
 n<-nrow(d)
 many(c("branch","strict"),function(t){
  u<-if(t=="strict")d$HAAO<0 & d$QPRT<0 else d$D<0
  s<-d$NAMPT>0;tab<-table(factor(u,levels=c(FALSE,TRUE)),factor(s,levels=c(FALSE,TRUE)))
  ci<-binom.test(sum(u&s),n)$conf.int
  data.frame(cohort=d$cohort[1],test=t,n=n,denovo_down=sum(u),salvage_up=sum(s),joint=sum(u&s),fraction=mean(u&s),
             low=ci[1],high=ci[2],expected=mean(u)*sum(s),other_direction=if(t=="strict")sum(d$HAAO>0 & d$QPRT>0 & d$NAMPT<0)else sum(d$D>0 & d$NAMPT<0),
             p=if(n>=10)fisher.test(tab)$p.value else NA)
 })
}
byco<-function(d,f)grp(d,"cohort",f)
pri<-dual(byco(prim,function(d)stat13(d,primary,TRUE)))
pn("05_Paired_AD",pri);print(pri[c("cohort","metric","avg","lo","hi","q","q_sign")])
opp<-adjust(byco(prim,both),"p","Holm","holm")
pn("06_Opposite_tests",opp)
pn("07_Joint_directions",adjust(byco(prim,joint)))
pn("08_Normal_pairs",dual(byco(ctl,function(d)stat13(d,primary,TRUE))))
pn("09_Normal_opposite",adjust(byco(ctl,both),"p","Holm","holm"))
pn("10_By_bank",dual(grp(prim,c("cohort","bank"),function(s)cbind(bank=s$bank[1],stat13(s)))))
pn("11_Thresholds",many(c(10,20,50),function(m)cbind(cut=m,dual(byco(pair(subset(mainset,diagnosis==ad),cut=m),stat13)))))
pn("12_Measure_sensitivity",dual(byco(prim,function(d)stat13(d,c("Bal01","Bal5","equal","countRatio","Sref","Dref",paste0("pct",genes))))))
# Leave the two proxy contributions on a common additive log-ratio scale.
part<-function(d){
 n<-log2((d$T_NAMPT+1)/(d$H_NAMPT+1));x<-log2((d$T_D+1)/(d$H_D+1))
 stopifnot(max(abs((n-x)-d$B))<1e-9)
 data.frame(d[c("cohort","id","diagnosis")],S_log=n,D_log=x,negative_D_log=-x,B=n-x)
}
pg<-part(clin);pn("13_Ratio_contributions",pg)
pn("14_Contribution_means",dual(grp(pg,c("cohort","diagnosis"),function(d)cbind(diagnosis=d$diagnosis[1],stat13(d,c("S_log","D_log","B"))))))
states<-dual(many(c("Adapt","Prolif","exAM","PVM"),function(s){
 u<-pair(subset(mainset,diagnosis==ad),s)
 byco(u,function(d)cbind(target=s,stat13(d)))
}))
pn("15_Other_states",states)
# Negative or positive covariance of paired changes is distinct from opposite mean shifts.
covariation<-function(d){
 s<-d$NAMPT;f<-function(k){
  x<-d[[k]];z<-cbind(1,log2(d$T_lib),log2(d$H_lib))
  if(nu(d$bank)>1)z<-cbind(z,model.matrix(~bank,d)[,-1,drop=FALSE])
  U<-drop(scale(qr.resid(qr(z),rank(x))));V<-drop(scale(qr.resid(qr(z),rank(s))))
  data.frame(cohort=d$cohort[1],gene=k,n=nrow(d),rho=cor(x,s,method="spearman"),robust(V,cbind(1,U,z[,-1])))
 }
 many(c("D","HAAO","QPRT"),f)
}
pn("16_Within_donor_change_correlation",adjust(byco(prim,covariation)))
# External published cell states. Report non-testable strata.
def<-data.frame(cohort=c("MTG","DLPFC","GEO174","GEO243"),target=c(rep("Micro-PVM_3-SEAAD",2),"MG1","ARM"),
  baseline=c(rep("Micro-PVM_2",2),"MG2","Homeostatic"),high=c("High","High","AD","A+T+"))
getext<-function(cut){
 many(seq_len(nrow(def)),function(i){
   r<-def[i,];d<-pair(A[A$cohort==r$cohort,],r$target,r$baseline,cut)
   if(!is.null(d)){d$high<-d$diagnosis==r$high;d}
 })
}
ext<-getext(10);high<-subset(ext,high)
pn("17_External_published_pairs",ext)
pn("18_External_high",dual(byco(high,stat13)))
pn("19_External_high_opposite",adjust(byco(high,both),"p","Holm","holm"))
pn("20_External_all",dual(byco(ext,stat13)))
pn("21_External_all_opposite",adjust(byco(ext,both),"p","Holm","holm"))
pn("22_External_eligibility",many(c(5,10,20),function(m)byco(getext(m),function(d)data.frame(cut=m,cohort=d$cohort[1],all=nrow(d),high=sum(d$high)))))



# ----- 04  disease -----
# Diagnosis-by-state term equals the AD coefficient in the model of paired changes.
dxstat<-function(d,setting="base",pre=""){
 if(setting=="age65")d<-subset(d,yrs>=65)
 d$dx<-as.numeric(d$diagnosis==ad)
 X<-model.matrix(switch(setting,age_sex_bank=~dx+yrs+sex+bank,raw=~dx,
     counts=~dx+yrs+sex+bank+log2(T_lib)+log2(H_lib)+log2(T_n)+log2(H_n),
     ~dx+yrs+sex+bank+log2(T_lib)+log2(H_lib)),d)
 many(primary,function(k){
  y<-d[[paste0(pre,k)]]
  data.frame(cohort=d$cohort[1],metric=k,setting=setting,n=nrow(d),AD=sum(d$dx),normal=sum(!d$dx),mean_AD=mean(y[d$dx==1]),mean_normal=mean(y[d$dx==0]),robust(y,X))
 })
}
dx<-adjust(byco(clin,dxstat));pn("23_Diagnosis_interaction",dx);print(dx[c("cohort","metric","beta","lo","hi","q")])
pn("24_Diagnosis_sensitivity",many(c("raw","age_sex_bank","age65","counts"),function(s)adjust(byco(clin,function(d)dxstat(d,s)))))
pn("25_Case_control_within_state",adjust(many(c("T_","H_"),function(s)cbind(state=if(s=="T_")"ADAM"else"Homeo",byco(clin,function(d)dxstat(d,pre=s)))) ))
# Direct unadjusted diagnostic contrasts in joint quadrant probabilities, separate from CPM inference.
pn("26_Diagnosis_quadrants",adjust(byco(clin,function(d)many(c("branch","strict"),function(s){
 u<-if(s=="branch")d$D<0 else d$HAAO<0&d$QPRT<0; a<-d$diagnosis==ad;v<-u&d$NAMPT>0
 t<-table(factor(a,levels=c(FALSE,TRUE)),factor(v,levels=c(FALSE,TRUE)));fit<-fisher.test(t)
 data.frame(cohort=d$cohort[1],type=s,n_AD=sum(a),both_AD=sum(v&a),n_normal=sum(!a),both_normal=sum(v&!a),
   OR=unname(fit$estimate),lo=fit$conf.int[1],hi=fit$conf.int[2],p=fit$p.value)
}))))
# Include true recovery zeros but never estimate expression from an empty state.
share<-grp(subset(mainset,state!="PVM"),"id",function(d){
 u<-d[1,c("id","cohort","bank","diagnosis","sex","yrs")]
 u$dx<-as.numeric(u$diagnosis==ad);u$N<-sum(d$n)
 u$nA<-sum(d$n[d$state=="ADAM"]);u$nH<-sum(d$n[d$state=="Homeo"])
 u$Apct<-100*u$nA/u$N;u$Hpct<-100*u$nH/u$N;u
})
pn("27_Recovery_donors",share)
comp<-adjust(byco(subset(share,N>=20),function(d){
 X<-model.matrix(~dx+yrs+sex+bank+log2(N),d)
 many(c("Apct","Hpct"),function(k)data.frame(cohort=d$cohort[1],metric=k,n=nrow(d),AD=sum(d$dx),normal=sum(!d$dx),
  mean_AD=mean(d[[k]][d$dx==1]),mean_normal=mean(d[[k]][d$dx==0]),robust(d[[k]],X)))
}))
pn("28_Recovery_diagnosis",comp)
# Only two states contribute to the mixed CPM; repeat each calculation with RNA weight fixed.
mix<-byco(clin,function(d){
 f<-d$T_lib/(d$T_lib+d$H_lib);w<-median(f);d$dx<-as.numeric(d$diagnosis==ad)
 m<-function(k,w)d[[paste0("H_",k)]]+d[[k]]*w
 getm<-function(w){
  r<-as.data.frame(setNames(lapply(c("D","NAMPT"),function(k)m(k,w)),c("D","NAMPT")))
  r$B<-log2((1+r$NAMPT)/(1+r$D));r
 }
 a<-getm(f);b<-getm(w);X<-model.matrix(~dx+yrs+sex+bank+log2(T_lib)+log2(H_lib),d)
 many(names(a),function(k){
  Y<-data.frame(observed=a[[k]],fixed=b[[k]],residual=a[[k]]-b[[k]])
  res<-many(names(Y),function(nm)data.frame(cohort=d$cohort[1],n=nrow(d),metric=k,weight=w,term=nm,robust(Y[[nm]],X)))
  stopifnot(abs(res$beta[1]-sum(res$beta[2:3]))<1e-7);res
 })
})
pn("29_Mixture",adjust(mix))
# Neuropathology is distinct from clinical diagnosis. Separate ordinal models by cohort and region.
pathstat<-function(d,ax){
 if(d$cohort[1]=="Fresh"){
   d$score<-as.numeric(if(ax=="CERAD")d$cerad else d$braak)
   d$pm<-as.numeric(d$pmi)
   d<-d[d$score%in%if(ax=="CERAD")1:4 else 0:6,]
   d<-subset(d,is.finite(pm)&pm>0&!is.na(site)&is.finite(yrs)&yrs>=18)
   X<-model.matrix(~score+yrs+sex+bank+site+log2(pm)+log2(T_lib)+log2(H_lib),d)
 }else{
   d$score<-if(ax=="CERAD")match(d$cerad,c("Absent","Sparse","Moderate","Frequent"))-1 else match(sub("Braak ","",d$braak),c("0","I","II","III","IV","V","VI"))-1
   # Use binned age and PMI in SEA-AD.
   d<-subset(d,is.finite(score)&!is.na(pmi)&is.finite(yrs))
   X<-model.matrix(~score+factor(yrs)+sex+pmi+log2(T_lib)+log2(H_lib),d)
 }
 many(primary,function(k)data.frame(cohort=d$cohort[1],stage=ax,metric=k,n=nrow(d),robust(d[[k]],X)))
}
path<-many(c("CERAD","Braak"),function(x)rbind(pathstat(pair(subset(A,cohort=="Fresh")),x),byco(subset(ext,cohort%in%c("MTG","DLPFC")),function(d)pathstat(d,x))))
pn("30_Pathology_slopes",adjust(path))
# Compare enrollment by stage and provide donor-paired phase summaries, without pooling SEA regions.
pn("31_SEA_stage",grp(subset(ext,cohort%in%c("DLPFC","MTG")),c("cohort","diagnosis"),function(v)cbind(stage=v$diagnosis[1],stat13(v))))
pn("32_SEA_overlap",data.frame(donor=intersect(sub("MTG[.]","",ext$id[ext$cohort=="MTG"]),sub("DLPFC[.]","",ext$id[ext$cohort=="DLPFC"]))))



# ----- 05  marker -----
# Independent marker definitions. No gene used for the outcomes enters the marker lists.
gmap<-unique(rd("New_sources.csv")[c("series","sample","donor","region","dx")])
stopifnot(!anyDuplicated(gmap$sample))
held<-c("CD9","PTPRG","P2RY13","CX3CR1");gkeep<-c(genes,held)
mkcell<-function(tag){
 x<-read.csv(file.path(D,paste0("Cells_",tag,".csv.gz")),colClasses=c(rep("character",3),rep("integer",23)))
 check<-rd(paste0(tag,"_audit.csv"));stopifnot(nrow(x)==sum(check$pan1),all(x[gkeep]>=0),all(x$lib>0))
 if(startsWith(tag,"GSE")){
   j<-gmap[match(x$donor,gmap$sample),];stopifnot(all(j$series==tag))
   x$donor<-j$donor;x$region<-j$region;x$diagnosis<-j$dx
   if(tag=="GSE160936")x$cohort<-paste0(tag,"_",j$region)
   keep<-rep(TRUE,nrow(x))
 }else{
   m<-A[A$cohort==tag,];i<-match(x$donor,m$donor)
   x$diagnosis<-m$diagnosis[i];x$region<-tag
   keep<-if(tag%in%core)x$donor%in%mainset$donor[mainset$cohort==tag]&x$state!="PVM" else rep(TRUE,nrow(x))
 }
 stopifnot(!anyNA(x$diagnosis))
 x$id<-paste(x$cohort,x$donor,sep=".")
 qc<-keep&x$pan>=2&x$nf>=200&x$nf<=6500&x$mt<=.1*x$lib&x$blood<2&x$pvm<2&x$other<=3
 x$gate<-ifelse(x$up>x$home,"T",ifelse(x$home>x$up,"H","tie"))
 x$strict<-ifelse(x$gate=="T",x$specific>=1,x$gate=="H"&x$anchor>=1)
 x$bin<-floor(2*log2(x$lib))
 x$n<-1
 qc1<-data.frame(tag=tag,rows=sum(check$rows),pan1=nrow(x),in_scope=sum(keep),qc=sum(qc),T=sum(qc&x$gate=="T"),H=sum(qc&x$gate=="H"),tie=sum(qc&x$gate=="tie"),strict=sum(qc&x$strict))
 tab<-as.data.frame(table(state=x$state[qc],gate=factor(x$gate[qc],levels=c("T","H","tie"))))
 tab<-data.frame(tag=tag,tab)
 x<-x[qc&x$gate!="tie",]
 key<-paste(x$id,x$bin,x$gate,x$strict,sep=".")
 v<-c("n","lib",gkeep);w<-x[!duplicated(key),c("cohort","id","diagnosis","region","bin","gate","strict")]
 w[v]<-rowsum(as.matrix(x[v])*1,key,reorder=FALSE)
 stopifnot(sum(w$n)==nrow(x))
 list(qc=qc1,markers=tab,counts=w)
}
mkd<-lapply(extra,mkcell)
coll<-function(n)join(lapply(mkd,"[[",n))
pn("33_Marker_selection",coll("qc"));pn("34_Marker_alignment",coll("markers"))
bins<-coll("counts")
pn("35_Marker_strata",bins)
pairmk<-function(policy,bins0=bins){
 z<-if(policy=="strict")bins0[bins0$strict,]else bins0
 if(policy=="unmatched")z$bin<-0
 key<-paste(z$id,z$bin,z$gate,sep="|")
 v<-c("n","lib",gkeep);info<-c("cohort","id","diagnosis","region")
 w<-z[!duplicated(key),c(info,"bin","gate")];w[v]<-rowsum(as.matrix(z[v]),key,reorder=FALSE)
 w$key<-paste(w$id,w$bin,sep="|")
 x<-w[w$gate=="T",];y<-w[w$gate=="H",];b<-intersect(x$key,y$key)
 x<-x[match(b,x$key),];y<-y[match(b,y$key),]
 stopifnot(identical(x$id,y$id),!anyDuplicated(x$key))
 wt<-pmin(x$n,y$n)
 total<-function(m)rowsum(as.matrix(m),x$id,reorder=FALSE)
 u<-x[!duplicated(x$id),info];u$overlap<-drop(total(wt))
 u$n_bins<-drop(total(rep(1,length(wt))))
 calc<-function(y){
   r<-as.data.frame(total(as.matrix(y[gkeep])*(wt*1e6/y$lib))/u$overlap)
   r$D<-(r$HAAO+r$QPRT)/2;r$B<-log2((1+r$NAMPT)/(1+r$D))
   r$n<-drop(total(y$n));r$lib<-drop(total(y$lib));r
 }
 a<-calc(x);b<-calc(y)
 u[paste0("T_",names(a))]<-a;u[paste0("H_",names(b))]<-b
 u[c(primary,held)]<-(a-b)[c(primary,held)]
 u$high<-u$diagnosis%in%c(ad,"High","AD");u$policy<-policy;u
}
pool<-many(c("matched","strict","unmatched"),pairmk)
pn("36_Reclassified_donor_pairs",pool)
pm<-subset(pool,policy=="matched"&overlap>=10);ph<-subset(pm,high)
flow<-grp(pool,c("policy","cohort","diagnosis"),function(d)data.frame(d[1,c("policy","cohort","diagnosis")],paired=nrow(d),n5=sum(d$overlap>=5),n10=sum(d$overlap>=10),n20=sum(d$overlap>=20)))
pn("37_Reclassified_eligibility",flow)



# ----- 06  transfer -----
# Families kept separate by design. No pooled cross-region or cross-platform test.
pn("38_Held_out_markers",dual(byco(pm,function(d)stat13(d,held))))
pn("39_Reclassified_high",dual(byco(ph,stat13)))
fam<-function(x){
 x$class<-ifelse(x$cohort%in%core,"internal",ifelse(grepl("GSE",x$cohort),"GEO","SEA"))
 grp(x,"class",function(d)adjust(d,"p","Holm","holm"))
}
mh<-fam(byco(ph,both));pn("40_Reclassified_high_opposite",mh)
pn("41_Reclassified_all",dual(byco(pm,stat13)))
pn("42_Reclassified_all_opposite",fam(byco(pm,both)))
pn("43_Reclassified_sensitivity",grp(subset(pool,high&overlap>=10), "policy",function(d)cbind(policy=d$policy[1],fam(byco(d,both)))))
pn("44_Reclassified_cutoffs",many(c(5,10,20),function(m)cbind(cut=m,fam(byco(subset(pool,policy=="matched"&high&overlap>=m),both)))))
pn("45_Reclassified_diagnosis",adjust(byco(subset(pm,diagnosis%in%c(ad,no,"AD")),function(d){
 n<-sum(d$high);m<-sum(!d$high)
 many(primary,function(k)data.frame(cohort=d$cohort[1],metric=k,AD=n,normal=m,eligible=min(n,m)>=5,
   robust(if(min(n,m)>=5)d[[k]]else numeric(0),cbind(1,as.numeric(d$high)))))
})))
pn("46_Reclassified_joint",adjust(byco(ph,joint)))



# ----- 07  support -----
# Added robustness checks. Account for trying two external definitions.
eo<-byco(high,both)
ef<-rbind(cbind(definition="published",eo),cbind(definition="marker",byco(subset(ph,!cohort%in%core),both)))
ef<-adjust(ef,"p","Holm_testable","holm")
ef$Holm_all<-p.adjust(ef$p,"holm",n=nrow(ef))
ef$BH_testable<-p.adjust(ef$p,"BH")
pn("47_External_joint_family",ef)
# Restrict both definitions to the SAME high-pathology or disease donors.
ea<-rbind(prim[,c("cohort","id",primary)],high[high$cohort%in%c("DLPFC","MTG"),c("cohort","id",primary)])
shared<-intersect(ea$id,ph$id)
cross<-many(c("published","marker","marker_minus_published"),function(s){
 u<-ea[match(shared,ea$id),];v<-ph[match(shared,ph$id),];stopifnot(identical(u$id,v$id))
 if(s=="marker")u[primary]<-v[primary]
 if(s=="marker_minus_published")u[primary]<-v[primary]-u[primary]
 cbind(definition=s,byco(u,stat13))
})
pn("48_Same_donors",adjust(cross))
# SEA-AD status contrasts with age-band, sex, PMI, target and comparator library adjustment.
meta<-A[!duplicated(A$id),]
sea<-subset(pm,cohort%in%c("MTG","DLPFC"))
sea[c("yrs","sex","pmi")]<-meta[match(sea$id,meta$id),c("yrs","sex","pmi")]
seaDx<-adjust(byco(sea,function(d){
 X<-model.matrix(~high+factor(yrs)+sex+pmi+log2(T_lib)+log2(H_lib),d)
 many(primary,function(k)data.frame(cohort=d$cohort[1],metric=k,n=nrow(d),high=sum(d$high),rest=sum(!d$high),robust(d[[k]],X)))
}))
pn("49_SEA_high_vs_rest",seaDx)
pn("50_Pair_zeros",grp(clin,c("cohort","diagnosis"),function(d){
 many(genes,function(k){
   x<-d[[paste0("H_",k)]]==0;y<-d[[paste0("T_",k)]]==0
   data.frame(cohort=d$cohort[1],diagnosis=d$diagnosis[1],n=nrow(d),gene=k,zero_H=sum(x),zero_T=sum(y),zero_both=sum(x&y))
 })
}))
# Depth-matched exact published labels, independent of marker contrasts. All pan-positive cells in the state,
# no restriction by alternative markers. Reduces confounding by RNA yield within each donor.
exactbin<-function(tag){
 x<-read.csv(file.path(D,paste0("Cells_",tag,".csv.gz")),colClasses=c(rep("character",3),rep("integer",23)))
 st<-if(tag%in%core)c("ADAM","Homeo")else c("Micro-PVM_3-SEAAD","Micro-PVM_2")
 x$id<-paste(tag,x$donor,sep=".")
 x<-x[x$id%in%ea$id&x$state%in%st,];x$gate<-ifelse(x$state==st[1],"T","H")
 x$bin<-floor(2*log2(x$lib));x$n<-1;x$region<-tag;x$diagnosis<-meta$diagnosis[match(x$id,meta$id)]
 key<-paste(x$id,x$bin,x$gate,sep=".")
 v<-c("n","lib",gkeep);w<-x[!duplicated(key),c("cohort","id","diagnosis","region","bin","gate")]
 w[v]<-rowsum(as.matrix(x[v])*1,key,reorder=FALSE);w
}
exb<-many(c(core,"DLPFC","MTG"),exactbin)
exd<-subset(pairmk("matched",exb),overlap>=10)
pn("51_Published_depth_pairs",exd)
pn("52_Published_depth_tests",adjust(byco(exd,both),"p","Holm","holm"))
pn("53_Published_depth_effects",dual(byco(exd,stat13)))
pn("54_Donor_selection",grp(mainset,c("cohort","diagnosis"),function(d){
 z<-d[!duplicated(d$id),];k<-z$id%in%clin$id
 data.frame(cohort=z$cohort[1],diagnosis=z$diagnosis[1],total=nrow(z),eligible=sum(k),pct=mean(k)*100,median_age_in=median(z$yrs[k]),median_age_out=median(z$yrs[!k]))
}))



# ----- 08  plots -----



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




# ----- 09  f1 -----
# Matched state contrasts and two distinct AD estimands
label13<-c(Fresh="FreshMG",Frozen="PsychAD",MTG="SEA-AD MTG",DLPFC="SEA-AD DLPFC",GEO174="GSE174367",GEO243="GSE243292",GSE204702="GSE204702",GSE157827="GSE157827",GSE160936_EC="GSE160936 EC",GSE160936_SSC="GSE160936 SSC")
fOne<-function(){
 for(i in 1:2){
   shift<-(i-1)*50;d<-prim[prim$cohort==core[i],]
   mark(shift+1,97.4,letters[i],paste(label13[core[i]]," | ",nrow(d)," AD donors",sep=""))
   j<-d$D<0&d$NAMPT>0
   ok<-j&d$HAAO<0&d$QPRT<0
   key10(shift+3,93.1,paste0("D lower, S higher   ",sum(j)),teal)
   key10(shift+28,93.1,paste("All other pairs  ",sum(!j)),blue)
   X<-xx(shift+8,shift+48,-40,30)
   Y<-function(z)xx(62,89.7,asinh(-45/22),asinh(630/22))(asinh(z/22))
   boxg((X(-40)+X(0))/2,(Y(0)+89.7)/2,X(0)-X(-40),89.7-Y(0),"#E4F3EF")
   for(k in seq(-40,30,10)){
     ln(X(k),62,X(k),89.7,if(k==0)ink else faint,if(k==0)1.1 else .8,if(k==0)2 else 1)
     tx(X(k),60.1,k,10,muted)
   }
   for(k in c(-40,0,25,75,200,500)){
     ln(X(-40),Y(k),X(30),Y(k),if(k==0)ink else faint,1,if(k==0)2 else 1)
     tx(X(-40)-.9,Y(k),k,10,muted,1)
   }
   for(v in c(FALSE,TRUE))pt(X(d$D[j==v]),Y(d$NAMPT[j==v]),alpha1(if(v)teal else blue,.72),1.15)
   tx(shift+28,56.9,"Change in mean HAAO and QPRT (CPM)",11.3,ink,.5,2)
   grid::grid.text("Change in NAMPT (CPM)",(shift+1.6)/100,.76,rot=90,gp=grid::gpar(col=ink,fontsize=11.3,fontface=2))
   tx(shift+47,87.7,paste0(sum(ok),"/",nrow(d)," strict"),11.4,rust,1,2)
 }
 ln(50,55,50,99);lineH(54)
 mark(1,51.4,"c","Mean changes by diagnosis")
 tx(1.5,47.5,"ADAM relative to Homeo, in CPM",10.7,muted,0)
 for(k in 1:4)tx(c(25,34.5,44,54)[k],43.6,c(genes,"D")[k],10.9,ink,.5,2)
 tx(1.5,43.6,"Source",10.7,muted,0,2);tx(16.5,43.6,"Group",10.7,muted,.5,2)
 mark(60,51.4,"d","Components of the log ratio")
 key10(61,47.5,"NAMPT",rust);key10(77,47.5,"Lower D",teal)
 tx(62,43.6,"Group",10.6,muted,0,2);tx(92,43.6,"Total",10.6,muted,0,2)
 target<-outRead(14)
 for(i in 1:4){
   y<-43.4-4.55*i;g<-core[ceiling(i/2)];di<-if(i%%2==1)ad else no
   d<-clin[clin$cohort==g&clin$diagnosis==di,];lab<-if(di==ad)"AD"else"Ctrl"
   tx(1.5,y,label13[g],10.7,ink,0,2);tx(16.5,y,paste(lab,nrow(d)),10.6,muted)
   for(k in 1:4){
     a<-mean(d[[primary[k]]]);pos<-c(25,34.5,44,54)[k];boxg(pos,y,9.05,4.16,if(a<0)"#DFEFED"else"#FCEAE1")
     tx(pos,y,fmt(a,2),11,if(a<0)teal else rust,.5,2)
   }
   z<-target[target$cohort==g&target$diagnosis==di,];a<-z$avg[1];b<--z$avg[2]
   tx(62,y,lab,10.6,muted,0)
   x<-68
   for(j in 1:2){w<-c(a,b)[j]*15.6;boxg(x+w/2,y,w-.09,3.2,c(rust,teal)[j]);tx(x+w/2,y,sprintf("%.2f",c(a,b)[j]),10,"white",.5,2);x<-x+w}
   tx(98.5,y,fmt(a+b,2),11,ink,1,2)
 }
 ln(59.4,23,59.4,52.9);lineH(21.5)
 mark(1,18.8,"e","Diagnosis × state interaction")
 mark(52,18.8,"f","ADAM fraction among microglia")
 for(i in 1:2){
   sh<-(i-1)*51;z<-if(i==1)subset(dx,metric=="B")else subset(comp,metric=="Apct")
   tx(sh+1.6,15.2,if(i==1)"AD − control in log-ratio change"else"AD − control in percentage points",10.8,muted,0)
   X<-if(i==1)xx(sh+13,sh+36,-1.9,.7)else xx(sh+12,sh+35,-1,8)
   for(k in if(i==1)c(-1.5,-1,-.5,0,.5)else c(0,2,4,6,8)){
     ln(X(k),4,X(k),13,if(k==0)ink else faint,1,if(k==0)2 else 1);tx(X(k),2.3,k,10.2,muted)
   }
   for(j in 1:2){
    y<-15.3-j*4.75;cc<-if(i==1)blue else teal
    tx(sh+1.5,y,label13[z$cohort[j]],10.6,ink,0,2)
    ln(X(z$lo[j]),y,X(z$hi[j]),y,cc,2.6);dot(X(z$beta[j]),y,cc,1.33)
    tx(sh+47.5,y,fmt(z$beta[j],2),11.5,cc,1,2)
   }
 }
 ln(50,.8,50,20.2)
}
figOut(Figs,"Figure_1_Branches",fOne)


# ----- 10  f2 -----
fTwo<-function(){
 mark(1,97.6,"a","External state contrasts in AD or high ADNC")
 tx(1.5,93.2,"Mean paired changes in CPM",11,muted,0)
 key10(30,93.2,"Lower",teal);key10(41,93.2,"Higher",rust)
 tx(98.2,93.2,"Holm P across both definitions",11,muted,1)
 pos<-c(36,46.5,57.5,68.5)
 tx(1.5,89.2,"Data source",10.7,ink,0,2);tx(27,89.2,"n",10.7,ink,.5,2)
 for(k in 1:4)tx(pos[k],89.2,primary[k],10.7,ink,.5,2)
 tx(80.5,89.2,"D vs S",10.7,ink,.5,2);tx(93,89.2,"Strict",10.7,ink,.5,2)
 cf<-c("DLPFC","MTG","GEO174","GEO243","DLPFC","MTG","GSE204702","GSE157827","GSE160936_EC","GSE160936_SSC")
 defs<-c(rep("published",4),rep("marker",6))
 boxg(3,79.5,3.5,15.5,"#DEEBF3");boxg(3,58.4,3.5,23.5,"#E3F2EE")
 for(i in 1:2)grid::grid.text(c("Published","Marker-based")[i],.03,c(.795,.584)[i],rot=90,gp=grid::gpar(col=c(blue,teal)[i],fontface=2,fontsize=10.8))
 for(i in 1:10){
   u<-ef[ef$definition==defs[i]&ef$cohort==cf[i],];y<-89.5-4*i-as.numeric(i>4)*1
   if(i==5)ln(1,71,99,71,faint2)
   tx(5.9,y,label13[cf[i]],10.7,ink,0,2);tx(27,y,u$n[1],11,if(u$n[1]>=10)ink else muted,.5,2)
   for(j in 1:4){
     v<-u[1,c("HAAO","QPRT","S","D")[j]];a<-min(.85,abs(v)/c(15,15,265,15)[j])
     co<-if(v<0)teal else rust
     boxg(pos[j],y,if(j<=2)10 else 11,3.65,alpha1(co,.085+.52*a))
     tx(pos[j],y,fmt(v,2),10.4,ink,.5,2)
   }
   for(j in 1:2)tx(c(80.5,93)[j],y,ifelse(is.na(u$Holm_testable[j]),"—",sprintf("%.3f",u$Holm_testable[j])),10.7,muted,.5,1)
 }
 tx(1.5,44.3,"—  Fewer than 10 donors. EC and SSC are paired regions from the same study.",10.6,muted,0)
 lineH(42)
 mark(1,39.3,"b","Within-donor log-ratio shifts")
 tx(1.4,35.1,"High ADNC or AD   |   marker-based states",10.6,muted,0)
 mark(53,39.3,"c","Effect of changing the labels")
 key10(53.5,35.1,"Published",blue);key10(70,35.1,"Marker-based",rust)
 X<-xx(16,49,-7,8)
 for(k in seq(-6,6,3)){
   ln(X(k),6.7,X(k),32.5,if(k==0)ink else faint,1,if(k==0)2 else 1)
   tx(X(k),5.1,k,10.4,muted)
 }
 for(i in 1:3){
   u<-c("DLPFC","MTG","GSE204702")[i];d<-ph$B[ph$cohort==u]
   loc<-33-i*8.4;co<-c(teal,blue,purple)[i]
   tx(1.4,loc+1.3,c("DLPFC","MTG","GSE204702")[i],10.5,co,0,2)
   tx(1.4,loc-1.3,paste0("n = ",length(d)),10.2,muted,0)
   dx1<-density(d,from=-7,to=8,bw=.8,n=240);y<-loc+5.25*dx1$y/max(dx1$y)
   grid::grid.polygon(c(X(-7),X(dx1$x),X(8))/100,c(loc,y,loc)/100,gp=grid::gpar(col=NA,fill=alpha1(co,.22)))
   curve1(X(dx1$x),y,co,1.7);ln(16,loc,49,loc,faint2)
   pt(X(d),rep(loc-1.5,length(d)),alpha1(co,.62),.88)
   pt(X(mean(d)),loc,rust,1.45,18)
 }
 tx(32,2,"Change in log₂[(NAMPT + 1)/(D + 1)]",10.8,ink,.5,2)
 ln(51,1,51,40)
 X<-xx(70,98,-13,1)
 for(k in seq(-12,0,3)){
   ln(X(k),6.7,X(k),32.5,if(k==0)ink else faint,1,if(k==0)2 else 1)
   tx(X(k),5.1,k,10.4,muted)
 }
 for(i in 1:4){
   g<-c("Fresh","Frozen","DLPFC","MTG")[i]
   w<-cross[cross$definition!="marker_minus_published"&cross$metric=="D"&cross$cohort==g,];y<-35.4-i*6.65
   tx(53.5,y+.9,label13[g],10.5,ink,0,2);tx(53.5,y-1.37,paste("n =",w$n[1]),10,muted,0)
   ln(X(w$avg[1]),y,X(w$avg[2]),y,faint2,3)
   for(j in 1:2){x<-X(w$avg[j]);col<-c(blue,rust)[j];dot(x,y,col,1.23);tx(x,y+c(2,-2)[j],fmt(w$avg[j],1),10.2,col,.5,2)}
 }
 tx(83,2,"Mean change in D (CPM)",10.8,ink,.5,2)
}
figOut(Figs,"Figure_2_Validation",fTwo)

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
 stopifnot(length(ids)==54,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Branches.png","Figure_2_Validation.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_13_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_13_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_13_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 54 tables. Results written to ",out)
 invisible(out)
}
  main()
})
