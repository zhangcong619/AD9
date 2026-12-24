# AD9  |  R source only  |  A12
# Local input directory: AD9_Stage5_0_12/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_12.zip
# Archive SHA-256: 1fdb2cbc38da60e81e71c9fd43872a94ac842c77bd091ac2d292ff80cc7d443e
# Original R SHA-256: 2766f0fbdc2d297a2f17e64f4346d3b14cb9591d3322e18c26ad3bfdd9387a6d
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 | Stage 5.0.12 | Kynurenine genes and myeloid expression programs in human AD
# source("E:/AD9/Stage5_0_12_AD9.R",encoding="UTF-8")
# Optional: set AD9_5012_MODE=full, AD9_PYTHON=..., AD9_5012_RAW=... to download and extract the public source matrices with the local optional Python reader. AD9_ROOT overrides the working directory.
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
 proj<-file.path(root,"AD9_Stage5_0_12")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="54d1bcd0ca9439eea1769e42bfc3e754")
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
D<-I
mode12<-Sys.getenv("AD9_5012_MODE","offline");stopifnot(mode12%in%c("offline","full"))
if(mode12=="full"){
 py<-Sys.getenv("AD9_PYTHON","python");raw<-Sys.getenv("AD9_5012_RAW",file.path(proj,"RawCache"))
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
 ok<-data.frame(file=files,match=vapply(files,eq,logical(1)))
 put(ok,"Source_equivalence",audit);stopifnot(all(ok$match));D<-cache
}
set.seed(5012)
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
coverage<-grp(a,"cohort",function(v){
 data.frame(cohort=v$cohort[1],pan,available=vapply(v[pan$gene],function(x)!all(is.na(x)),logical(1)),
       counts=colSums(v[pan$gene]),positive=colSums(v[paste0("det_",pan$gene)]),n=sum(v$n))
})
pn("01_Coverage",coverage)
panels<-lapply(sets,function(x)setdiff(x,coverage$gene[coverage$cohort%in%core&!coverage$available]))
stopifnot(identical(panels$Kyn,K),min(lengths(panels[c(M,ctrl)]))>=4)
pn("02_Sample_flow",grp(a,c("cohort","bank","diagnosis"),function(v)data.frame(v[1,c("cohort","bank","diagnosis")],donors=nu(v$id),objects=sum(v$n),groups=nrow(v))))
pn("03_State_counts",grp(a,c("cohort","state"),function(v)data.frame(v[1,c("cohort","state")],donors=nu(v$id),objects=sum(v$n),ge10=sum(v$n>=10),ge20=sum(v$n>=20),ge50=sum(v$n>=50),median_depth=median(v$lib/v$n))))
pn("04_Marker_profiles",grp(a,c("cohort","state"),function(v)data.frame(v[1,c("cohort","state")],n=sum(v$n),as.list(colSums(v[pan$gene])/sum(v$lib)*1e6))))
# Scores expressed as log2(1 + pooled CPM), and an equal-gene sensitivity definition.
score<-function(x){
 u<-x[c("cohort","bank","donor","id","diagnosis","state","age","sex","cerad","braak","pmi","site","n","lib","key")]
 u$depth<-x$lib/x$n
 u[K]<-x[K]*1e6/x$lib
 u[paste0("d_",K)]<-x[paste0("det_",K)]*100/x$n
 for(nm in c(M,ctrl)){
  X<-as.matrix(x[panels[[nm]]])*1e6/x$lib
  u[[nm]]<-log2(1+rowSums(X,na.rm=TRUE))
  u[[paste0("eq_",nm)]]<-rowMeans(log2(1+X),na.rm=TRUE)
 }
 u
}
A<-score(a);A1<-score(subset(h,half==1));A2<-score(subset(h,half==2))
pn("05_Donor_state",A)
AD<-"Alzheimer disease";NO<-"normal";mainset<-subset(A,cohort%in%core&diagnosis==AD)
pair<-function(d,s="ADAM",ref="Homeo",cut=20){
 x<-d[d$state==s & d$n>=cut,];y<-d[d$state==ref & d$n>=cut,]
 ii<-intersect(x$id,y$id)
 x<-x[match(ii,x$id),];y<-y[match(ii,y$id),]
 stopifnot(!anyDuplicated(x$id),identical(x$id,y$id),identical(x$diagnosis,y$diagnosis))
 k<-c("n","lib","depth",full,paste0("d_",K),paste0("eq_",c(M,ctrl)))
 u<-x[c("cohort","bank","donor","id","diagnosis","age","sex","cerad","braak","pmi","site")]
 u$target<-rep(s,nrow(x));u$reference<-rep(ref,nrow(x))
 u[paste0("T_",k)]<-x[k];u[paste0("H_",k)]<-y[k]
 u[k]<-x[k]-y[k];u
}
prim<-pair(mainset)
pn("06_AD_pairs",prim)
print(table(prim$cohort,prim$bank))


# ----- 03  compare -----
adjust<-function(x,nm="p",new="q"){x[[new]]<-p.adjust(x[[nm]],"BH");x}
# Mean paired change. CIs resample intact donors, excluding no zeros.
dd<-function(d,metrics=Y,boot=FALSE){
 if(!nrow(d))return(NULL)
 n<-nrow(d);b<-if(boot && n>=10)matrix(sample.int(n,n*5000L,replace=TRUE),nrow=n)else NULL
 many(metrics,function(k){
  x<-d[[k]];avg<-mean(x);v<-sd(x)
  pos<-sum(x>1e-9);neg<-sum(x< -1e-9)
  t0<-n>=10 && is.finite(v)&&v>0
  lim<-if(!t0)c(NA,NA)else if(is.null(b))avg+c(-1,1)*qt(.975,n-1)*v/sqrt(n) else quantile(colMeans(matrix(x[b],n)),c(.025,.975),names=FALSE)
  loo<-if(n>=2)range((sum(x)-x)/(n-1))else c(NA,NA)
  data.frame(cohort=d$cohort[1],target=d$target[1],reference=d$reference[1],metric=k,n=n,
     H=mean(d[[paste0("H_",k)]]),T=mean(d[[paste0("T_",k)]]),avg=avg,lo=lim[1],hi=lim[2],med=median(x),up=pos,down=neg,ties=n-pos-neg,
     loo_min=loo[1],loo_max=loo[2],p=if(t0)2*stats::pt(-abs(avg*sqrt(n)/v),n-1)else NA_real_,
     p_sign=if(n>=10&&pos+neg>0)binom.test(pos,pos+neg)$p.value else NA_real_)
 })
}
joint<-grp(prim,"cohort",function(d){
 x<-as.matrix(d[K]);n<-nrow(x);k<-ncol(x);mu<-colMeans(x)
 T2<-n*drop(crossprod(mu,solve(cov(x),mu)));Fstat<-T2*(n-k)/(k*(n-1))
 data.frame(cohort=d$cohort[1],n=n,T2=T2,Fstat=Fstat,df1=k,df2=n-k,p=pf(Fstat,k,n-k,lower.tail=FALSE))
})
pn("07_Joint_shift",adjust(joint))
dual<-function(z)adjust(adjust(z),"p_sign","q_sign")
pri<-dual(grp(prim,"cohort",function(d)dd(d,K,TRUE)))
pn("08_Main_genes",pri);print(pri[c("cohort","metric","n","avg","lo","hi","p","q","q_sign")])
modres<-dual(grp(prim,"cohort",function(d)dd(d,M,TRUE)))
pn("09_Main_programs",modres)
pn("10_Detection",dual(grp(prim,"cohort",function(d)dd(d,paste0("d_",K)))))
pn("11_Thresholds",many(c(10,20,50),function(t)cbind(cut=t,dual(grp(pair(mainset,cut=t),"cohort",function(d)dd(d,K)))) ))
pn("12_Bank",dual(grp(prim,c("cohort","bank"),function(d)cbind(bank=d$bank[1],dd(d,K)))))
addstates<-c("Adapt","Prolif","exAM","PVM")
states<-dual(many(addstates,function(s)grp(pair(mainset,s),"cohort",dd)))
pn("13_Other_states",states)
sdef<-data.frame(cohort=co[-(1:2)],target=c(rep("Micro-PVM_3-SEAAD",2),"MG1","ARM"),ref=c(rep("Micro-PVM_2",2),"MG2","Homeostatic"))
external<-many(seq_len(nrow(sdef)),function(i)pair(A[A$cohort==sdef$cohort[i],],sdef$target[i],sdef$ref[i],10))
pn("14_External_pairs",external)
ext<-dual(grp(external,"cohort",dd))
pn("15_External_shifts",ext)
pn("16_External_eligibility",many(seq_len(nrow(sdef)),function(i){
 z<-A[A$cohort==sdef$cohort[i],]
 many(c(1,5,10,20),function(t){d<-pair(z,sdef$target[i],sdef$ref[i],t)
   data.frame(sdef[i,],cut=t,total=nu(z$id),pairs=nrow(d),highest=sum(d$diagnosis%in%c("High","AD","A+T+")))})
}))
# Explicit external high-pathology subset, separate from mixed-stage totals.
high<-subset(external,diagnosis%in%c("High","AD","A+T+"))
pn("17_External_high",dual(grp(high,"cohort",dd)))


# ----- 04  assoc -----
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
resrank<-function(x,z)qr.resid(qr(z),rank(x))
partial<-function(x,y,z){
 u<-resrank(x,z);v<-resrank(y,z)
 if(min(sd(u),sd(v))<1e-10)return(data.frame(rho=NA_real_,p=NA_real_,pcor_lower=NA_real_,pcor_upper=NA_real_))
 fit<-robust(as.numeric(scale(v)),cbind(1,as.numeric(scale(u)),z[,-1,drop=FALSE]))
 data.frame(rho=cor(u,v),p=fit$p,pcor_lower=fit$lo,pcor_upper=fit$hi)
}
# Paired rank changes with brain bank and both log library sizes partialled out.
Zmat<-function(d,bank=TRUE,more=FALSE){
 z<-cbind(1,log2(d$T_lib),log2(d$H_lib))
 if(bank&&nu(d$bank)>1)z<-cbind(z,model.matrix(~bank,d)[,-1,drop=FALSE])
 if(more)z<-cbind(z,log2(d$T_n),log2(d$H_n))
 z
}
assoc<-function(d,e=d,metrics=M,pre="",eq=FALSE,more=FALSE){
 if(nrow(d)<10)return(NULL)
 e<-e[match(d$id,e$id),];stopifnot(identical(d$id,e$id))
 z<-Zmat(d,more=more)
 if(pre!=""){
  z<-cbind(1,log2(d[[paste0(pre,"lib")]]))
  if(nu(d$bank)>1)z<-cbind(z,model.matrix(~bank,d)[,-1,drop=FALSE])
 }
 many(K,function(k)many(metrics,function(m){
  x<-d[[paste0(pre,k)]]; y<-e[[paste0(pre,if(eq)"eq_"else"",m)]]
  data.frame(cohort=d$cohort[1],gene=k,program=m,n=nrow(d),simple=cor(x,y,method="spearman"),partial(x,y,z))
 }))
}
mainA<-adjust(grp(prim,"cohort",assoc))
pn("18_Delta_associations",mainA);print(mainA[c("cohort","gene","program","rho","p","q")])
pn("19_State_associations",adjust(many(c("T_","H_"),function(s)cbind(state=if(s=="T_")"ADAM"else"Homeo",grp(prim,"cohort",function(d)assoc(d,pre=s)))) ))
pn("20_Reference_program",adjust(grp(prim,"cohort",function(d)assoc(d,metrics=ctrl))))
pn("21_Association_sensitivity",many(c("equal_gene","depth_and_n"),function(s)cbind(setting=s,adjust(grp(prim,"cohort",function(d)assoc(d,eq=s=="equal_gene",more=s=="depth_and_n"))))))
# Cross-half estimates are sensitivity analyses, not new donor samples. Covariates from both halves.
halfdata<-lapply(list(A1,A2),function(x)pair(x[x$id%in%prim$id,],cut=1))
splitstats<-grp(prim,"cohort",function(d){
 z<-Zmat(d)
 one<-halfdata[[1]][match(d$id,halfdata[[1]]$id),]
 two<-halfdata[[2]][match(d$id,halfdata[[2]]$id),]
 stopifnot(identical(d$id,one$id),identical(d$id,two$id),all(one$H_n+two$H_n==d$H_n),all(one$T_n+two$T_n==d$T_n))
 many(K,function(k)many(M,function(m){
  r1<-partial(one[[k]],two[[m]],z);r2<-partial(two[[k]],one[[m]],z)
  data.frame(cohort=d$cohort[1],gene=k,program=m,n=nrow(d),rho_AB=r1$rho,rho_BA=r2$rho,avg=(r1$rho+r2$rho)/2)
 }))
})
pn("22_Cross_half",splitstats)
pn("23_External_associations",adjust(grp(external,"cohort",assoc)))
# Examine individual module members in parallel, leaving the primary sets fixed.
genes1<-unlist(panels[M],use.names=FALSE)
vv<-a[match(paste0(prim$id,".ADAM"),a$key),]
ww<-a[match(paste0(prim$id,".Homeo"),a$key),]
chg<-vv[genes1]*1e6/vv$lib-ww[genes1]*1e6/ww$lib
members<-dual(many(core,function(k){
 ix<-which(prim$cohort==k);x<-prim[ix,];x[genes1]<-chg[ix,];x[paste0("T_",genes1)]<-vv[ix,genes1]*1e6/vv$lib[ix];x[paste0("H_",genes1)]<-ww[ix,genes1]*1e6/ww$lib[ix]
 r<-dd(x,genes1);r$module<-pan$module[match(r$metric,pan$gene)];r
}))
pn("24_Program_members",members)


# ----- 05  disease -----
# Diagnosis and pathology. Derive age from public age bins (90+ represented by 90).
demo<-function(d){
 d$years<-suppressWarnings(as.numeric(sub("^([0-9]+).*","\\1",d$age)))
 d$age0<-d$years/10
 d$clin<-as.numeric(d$diagnosis==AD)
 d$sex<-factor(d$sex)
 d
}
valid<-function(d)subset(d,is.finite(years)&years>=18 & !is.na(sex) & sex%in%c("male","female"))
clin<-valid(demo(subset(A,cohort%in%core&diagnosis%in%c(AD,NO)&bank!="H")))
pairedDx<-pair(clin)
pn("25_Clinical_pairs",pairedDx)
# Paired differences across diagnostic groups versus separate within-state associations.
dxmodel<-function(d,terms=Y){
 d<-demo(d);XX<-model.matrix(~clin+age0+sex+bank+log2(T_lib)+log2(H_lib),d)
 many(c("delta","Homeo","ADAM"),function(s)many(terms,function(k){
  pre<-switch(s,delta="",Homeo="H_",ADAM="T_");y<-d[[paste0(pre,k)]]
  data.frame(cohort=d$cohort[1],term=s,metric=k,n=nrow(d),AD=sum(d$clin),normal=sum(1-d$clin),
   meanAD=mean(y[d$clin==1]),meanNO=mean(y[d$clin==0]),robust(y,XX))
 }))
}
dxmodels<-grp(pairedDx,"cohort",dxmodel)
pn("26_Diagnosis_interactions",adjust(subset(dxmodels,term=="delta")))
pn("27_Withintype_diagnosis",adjust(subset(dxmodels,term!="delta")))
# Regression among all donors with >=20 observations in one state, no selection on the comparator.
single<-grp(subset(clin,state%in%c("ADAM","Homeo","PVM")&n>=20),c("cohort","state"),function(d){
 X<-model.matrix(~clin+age0+sex+bank+log2(lib),droplevels(d))
 many(Y,function(y)data.frame(cohort=d$cohort[1],target=d$state[1],metric=y,n=nrow(d),AD=sum(d$clin),normal=sum(!d$clin),robust(d[[y]],X)))
})
pn("28_Single_state_diagnosis",adjust(single))
# Include true recovery zeros for an absent ADAM state, never insert a zero for expression.
mixD<-grp(subset(clin,state!="PVM"),"id",function(d){
 data.frame(d[1,c("id","cohort","bank","diagnosis","age","sex","age0","clin")],
 N=sum(d$n),nA=sum(d$n[d$state=="ADAM"]),nH=sum(d$n[d$state=="Homeo"]),
 Apct=100*sum(d$n[d$state=="ADAM"])/sum(d$n),Hpct=100*sum(d$n[d$state=="Homeo"])/sum(d$n),lib=sum(d$lib))
})
pn("29_Recovery_donors",mixD)
abundance<-grp(subset(mixD,N>=20),"cohort",function(d){
 X<-model.matrix(~clin+age0+sex+bank+log2(N),droplevels(d))
 many(c("Apct","Hpct"),function(k){
  y<-d[[k]];data.frame(cohort=d$cohort[1],metric=k,n=nrow(d),AD=sum(d$clin),normal=sum(!d$clin),
   meanAD=mean(y[d$clin==1]),meanNO=mean(y[d$clin==0]),robust(y,X))
 })
})
pn("30_Diagnosis_recovery",adjust(abundance))
# FreshMG scored donors include non-AD neurological labels. CERAD coded 1 to 4; exclude missing, -1 and zero.
cp<-valid(demo(pair(subset(A,cohort=="Fresh"))))
cp$score<-as.numeric(cp$cerad);cp$bp<-as.numeric(cp$braak);cp$pm<-as.numeric(cp$pmi)
cp<-subset(cp,score%in%1:4&is.finite(pm)&pm>0 & !is.na(site))
pn("31_CERAD_eligible",cp)
cerad12<-function(d,ax="score"){
 X<-model.matrix(reformulate(c(ax,"age0","sex","bank","site","log2(pm)","log2(T_lib)","log2(H_lib)")),droplevels(d))
 many(c("delta","Homeo","ADAM"),function(s)many(Y,function(k){
  pre<-switch(s,delta="",Homeo="H_",ADAM="T_")
  data.frame(axis=ax,term=s,metric=k,n=nrow(d),robust(d[[paste0(pre,k)]],X))
 }))
}
pn("32_CERAD",adjust(cerad12(cp)))
pn("33_Braak",adjust(cerad12(subset(cp,bp%in%0:6),"bp")))
# Two-state exact descriptive decomposition. Hold the RNA share at the cohort median.
# Mix = H + w*(T-H). Deviations in w include both frequency and per-cell library size.
decon<-grp(pairedDx,"cohort",function(d){
 d<-demo(d);w<-d$T_lib/(d$T_lib+d$H_lib);w0<-median(w)
 X<-model.matrix(~clin+age0+sex+bank+log2(T_lib)+log2(H_lib),droplevels(d))
 many(K,function(k){
  hh<-d[[paste0("H_",k)]];tt<-d[[paste0("T_",k)]]
  mix<-(1-w)*hh+w*tt;fixed<-(1-w0)*hh+w0*tt;weight<-(w-w0)*(tt-hh)
  stopifnot(max(abs(mix-weight-fixed))<1e-8)
  z<-data.frame(mix,fixed,weight)
  tab<-many(names(z),function(j)data.frame(cohort=d$cohort[1],metric=k,n=nrow(d),w0=w0,component=j,robust(z[[j]],X)))
  stopifnot(abs(tab$beta[1]-sum(tab$beta[2:3]))<1e-6);tab
 })
})
pn("34_Mixture_parts",adjust(decon))


# ----- 06  check -----
# Additional measurements including normal-only state shifts, coverage and split robustness.
normalpairs<-pair(subset(clin,diagnosis==NO))
pn("35_Normal_pairs",dual(grp(normalpairs,"cohort",dd)))
pn("36_Phase_coverage",grp(prim,"cohort",function(d)many(K,function(k){
 x<-d[[paste0("T_",k)]];y<-d[[paste0("H_",k)]]
 data.frame(cohort=d$cohort[1],gene=k,n=nrow(d),Apos=sum(x>0),Hpos=sum(y>0),both=sum(y>0&x>0),neither=sum(x==0&y==0),
    nA_med=median(d$T_n),nH_med=median(d$H_n),Alib_med=median(d$T_lib),Hlib_med=median(d$H_lib))
})))
# Count-weighted ratio and fixed reference panel (separate from donor-mean CPM).
refadj<-grp(prim,"cohort",function(d){
 v<-d
 for(k in K){
  for(pre in c("T_","H_")){
    j<-paste0(pre,k);v[[j]]<-d[[j]]/(2^d[[paste0(pre,"Reference")]]-1)*1000
  }
  v[[k]]<-v[[paste0("T_",k)]]-v[[paste0("H_",k)]]
 }
 if(any(!is.finite(as.matrix(v[K]))))return(NULL)
 dd(v,K)
})
if(!is.null(refadj))pn("37_Reference_scaled",dual(refadj))
# No cross-source pooling. A shared donor can contribute to both SEA-AD regions.
shared<-intersect(external$donor[external$cohort=="MTG"],external$donor[external$cohort=="DLPFC"])
pn("38_SEA_overlap",data.frame(donor=shared))
# Disaggregated signs in the same donor, with co-occurrence separated from dependence.
bn<-function(x,y,l=0,h=0){
 k<-x<l;z<-y>h
 mat<-table(factor(k,levels=c(FALSE,TRUE)),factor(z,levels=c(FALSE,TRUE)))
 fit<-fisher.test(mat)
 data.frame(n=length(x),gene_down=sum(k),other_up=sum(z),joint=sum(k&z),expected=mean(k)*sum(z),OR=unname(fit$estimate),p=fit$p.value)
}
pn("39_Cooccurrence",adjust(grp(prim,"cohort",function(d)many(K,function(k)many(M,function(m){
 data.frame(cohort=d$cohort[1],gene=k,program=m,bn(d[[k]],d[[m]]))
})))))
pn("40_Module_definitions",many(names(panels),function(t)data.frame(module=t,gene=panels[[t]])))
# Stratification on sex, continuous age and brain bank, sensitivity of primary association.
pn("41_Age_sex_associations",adjust(grp(valid(demo(prim)),"cohort",function(d){
 Z<-cbind(Zmat(d),d$age0,model.matrix(~sex,d)[,-1,drop=FALSE])
 many(K,function(k)many(M,function(m)data.frame(cohort=d$cohort[1],gene=k,program=m,n=nrow(d),partial(d[[k]],d[[m]],Z))))
})))
# Independent covariate model without library depth adjustment for the diagnosis interaction.
pn("42_Clinical_sensitivity",adjust(grp(demo(pairedDx),"cohort",function(d){
 X<-model.matrix(~clin+age0+sex+bank,droplevels(d))
 many(Y,function(y)data.frame(cohort=d$cohort[1],metric=y,n=nrow(d),robust(d[[y]],X)))
})))
# Secondary paired score using the mean of per-gene log expression instead of summed counts.
pn("43_Program_sensitivity",dual(grp(prim,"cohort",function(d)dd(d,paste0("eq_",M)))))

# Extra diagnostics for the two genes with concordant negative estimates.
joint2<-function(d){
 x<-d$HAAO<0;y<-d$QPRT<0
 T<-table(factor(x,levels=c(FALSE,TRUE)),factor(y,levels=c(FALSE,TRUE)))
 data.frame(cohort=d$cohort[1],n=nrow(d),HAAO_down=sum(x),QPRT_down=sum(y),both=sum(x&y),
  expected=mean(x)*sum(y),p=fisher.test(T)$p.value)
}
pn("44_Double_decrease",adjust(grp(prim,"cohort",joint2)))
agepairs<-valid(demo(pairedDx))
aged<-grp(subset(agepairs,years>=65),"cohort",dxmodel)
pn("45_Interaction_age65",adjust(subset(aged,term=="delta")))
# Sign flips test the symmetric paired null. Use a fixed random seed and plus-one P values.
set.seed(501201)
perm<-grp(prim,"cohort",function(d){
 X<-as.matrix(d[K]);n<-nrow(X);B<-19999L
 Z<-matrix(sample(c(-1,1),n*B,replace=TRUE),B,n)
 mean0<-Z%*%X/n;obs<-colMeans(X)
 a<-abs(sweep(mean0,2,abs(obs),FUN="/"))
 data.frame(cohort=d$cohort[1],gene=K,B=B,p=(colSums(a>=1-1e-12)+1)/(B+1))
})
pn("46_Paired_sign_flip",adjust(perm))
# Exploratory follow-up, kept separate from the primary tests.
# Estimate recovery gradients without requiring a minimum number in ADAM.
rawF<-valid(demo(subset(A,cohort=="Fresh"&state!="PVM")))
fcomp<-grp(rawF,"id",function(v){
 u<-v[1,c("id","age0","sex","bank","site","pmi","cerad","braak")]
 u$N<-sum(v$n);u$Apct<-100*sum(v$n[v$state=="ADAM"])/u$N
 u$Hpct<-100*sum(v$n[v$state=="Homeo"])/u$N;u
})
fg<-transform(fcomp,cerad=as.numeric(cerad),braak=as.numeric(braak),pmi=as.numeric(pmi))
fg<-subset(fg,N>=20&is.finite(pmi)&pmi>0&!is.na(site))
pn("47_Stage_recovery",adjust(many(c("cerad","braak"),function(ax){
 d<-fg[fg[[ax]]%in%if(ax=="cerad")1:4 else 0:6,]
 z<-model.matrix(reformulate(c(ax,"age0","sex","bank","site","log2(pmi)","log2(N)")),droplevels(d))
 many(c("Apct","Hpct"),function(k)data.frame(axis=ax,metric=k,n=nrow(d),robust(d[[k]],z)))
})))
# Composition sensitivity to age and an alternative logit scale with a 0.5 continuity correction.
pn("48_Recovery_sensitivity",adjust(grp(subset(mixD,N>=20),"cohort",function(x){
 many(c("age65","logit","age65_unweighted","bank_age_slope"),function(s){
  d<-if(startsWith(s,"age65"))subset(x,age0>=6.5)else x
  y<-if(s=="logit")log((d$nA+.5)/(d$N-d$nA+.5))else d$Apct
  z<-model.matrix(switch(s,age65_unweighted=~clin+age0+sex+bank,bank_age_slope=~clin+age0*bank+sex+log2(N),~clin+age0+sex+bank+log2(N)),droplevels(d))
  data.frame(cohort=d$cohort[1],model=s,n=nrow(d),AD=sum(d$clin),normal=sum(!d$clin),robust(y,z))
 })
})))
# Post hoc check of the single-state diagnosis screen. All five genes within Homeo.
pn("49_Homeo_sensitivity",adjust(grp(subset(clin,state=="Homeo"&n>=20),"cohort",function(x){
 many(c("age65","n50","log_CPM","omit_depth","bank1","bank2"),function(s){
   d<-switch(s,age65=subset(x,years>=65),n50=subset(x,n>=50),bank1=x[x$bank==sort(unique(x$bank))[1],],bank2=x[x$bank==sort(unique(x$bank))[2],],x)
   Z<-model.matrix(if(startsWith(s,"bank"))~clin+age0+sex+log2(lib) else if(s=="omit_depth")~clin+age0+sex+bank else ~clin+age0+sex+bank+log2(lib),droplevels(d))
   many(K,function(k)data.frame(cohort=d$cohort[1],model=s,bank=paste(sort(unique(d$bank)),collapse="+"),n=nrow(d),AD=sum(d$clin),normal=sum(!d$clin),gene=k,robust(if(s=="log_CPM")log2(1+d[[k]])else d[[k]],Z)))
 })
})))
# Orthogonal sensitivity for composition: omit exAM and proliferating cells from denominator.
mix2<-grp(subset(clin,state%in%c("ADAM","Homeo","Adapt")),"id",function(d){
 data.frame(d[1,c("id","cohort","bank","diagnosis","age","sex","age0","clin")],N=sum(d$n),nA=sum(d$n[d$state=="ADAM"]),Apct=100*sum(d$n[d$state=="ADAM"])/sum(d$n))})
pn("50_Recovery_restricted",adjust(grp(subset(mix2,N>=20),"cohort",function(d){
 data.frame(cohort=d$cohort[1],n=nrow(d),AD=sum(d$clin),normal=sum(!d$clin),robust(d$Apct,model.matrix(~clin+age0+sex+bank+log2(N),droplevels(d))))
})))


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
# Display effect sizes on native CPM scales, showing every donor within each gene.
names12<-c(Fresh="FreshMG",Frozen="PsychAD",MTG="MTG",DLPFC="DLPFC",GEO174="GSE174367")
coCol<-c(Fresh=teal,Frozen=blue)
q12<-function(x)ifelse(is.na(x),"NA",ifelse(x<1e-3,formatC(x,format="e",digits=1),sprintf("%.3f",x)))
kord<-c("AFMID","KMO","KYNU","HAAO","QPRT")
legend12<-function(x,y,col,t){dot(x,y,col,1.25);tx(x+1.6,y,t,10.5,ink,0,2)}
gene12<-function(x,y,k,sz=12,adjust=.5)tx(x,y,k,sz,if(k%in%c('HAAO','QPRT'))rust else ink,adjust,4)
div12<-function(z,a=.7)grDevices::colorRampPalette(c("#285789","#94B5D3","#FCFCFA","#DD9378","#AF4125"))(201)[round(101+100*max(-1,min(1,z/a)))]
fOne<-function(){
 mark(1,97.2,"a","Kynurenine pathway expression across microglial states in AD")
 legend12(3,93,teal,sprintf("FreshMG   %d donors",sum(prim$cohort=="Fresh")))
 legend12(30,93,blue,sprintf("PsychAD   %d donors",sum(prim$cohort=="Frozen")))
 tx(98.2,93,"Each dot is one donor     |     Mean and 95% bootstrap CI",10.6,muted,1)
 for(j in 1:5){
  k<-kord[j];x<-10.3+19.85*(j-1);w<-8.55;gene12(x,88.9,k,14)
  vals<-prim[[k]];lim<-max(abs(vals))*1.05;f<-xx(x-w,x+w,-lim,lim)
  if(j>1)ln(x-9.95,56.8,x-9.95,90,faint,1)
  tick<-max(pretty(c(0,lim),n=3)[pretty(c(0,lim),n=3)<=lim*.93]);if(tick<1)tick<-1
  for(i in 1:2){
   cc<-core[i];d<-prim[prim$cohort==cc,k];col<-coCol[cc];y<-79.9-(i-1)*14.8
   est<-pri[pri$metric==k&pri$cohort==cc,]
   den<-density(d,from=-lim,to=lim,n=256)
   u<-f(den$x);yy<-y+den$y/max(den$y)*5.8
   grid::grid.polygon(c(u,rev(u))/100,c(yy,rep(y,length(u)))/100,gp=grid::gpar(fill=alpha1(col,.16),col=NA))
   curve1(u,yy,col,1.25);ln(x-w,y,x+w,y,muted,.85)
   ln(x,y-3.1,x,y+6.4,muted,1,2)
   # deterministic vertical spread; no horizontal jitter
   pt(f(d),y-1.85+((seq_along(d)*.61803399)%%1-.5)*2.35,alpha1(col,if(i==1).64 else .46),.56)
   ln(f(est$lo),y+.55,f(est$hi),y+.55,ink,2.1)
   pt(f(est$avg),y+.55,ink,1.25,18)
   tx(x,y-4.95,paste0(fmt(est$avg,2),"     q ",q12(est$q)),10.3,col,.5,2)
  }
  ln(f(-tick),58.1,f(tick),58.1,faint2,.9)
  for(s in c(-tick,0,tick)){ln(f(s),58.45,f(s),57.8,muted,.85);tx(f(s),56.6,s,9,muted)}
 }
 tx(50,53.5,"AD-associated minus homeostatic microglia (CPM)     /     Gene-specific axes",11,ink,.5,2)
 lineH(51.3)
 mark(1,48.2,"b","Paired shifts by cell state")
 mark(49.8,48.2,"c","HAAO and QPRT in the same donors")
 ln(48.5,2,48.5,50,faint2,1)
 tx(1.3,44.5,"Mean difference / SD of paired differences",10.4,muted,0)
 tx(50.5,44.5,"Shaded quadrant indicates lower expression of both genes",10,muted,0)
 for(j in 1:5)gene12(14.6+7.2*(j-1),40.6,kord[j],10.5)
 states12<-c("ADAM","Adapt","Prolif","exAM","PVM")
 for(i in 1:2){
  cc<-core[i];col<-coCol[cc];u<-39.4-(i-1)*17.3
  tx(1.25,u-1.35,names12[cc],11.4,col,0,2)
  for(r in 1:5){
   y<-u-1.35-r*2.9;st<-states12[r]
   tx(1.3,y,st,10,if(r==1)ink else muted,0,if(r==1)2 else 1)
   s<-pair(mainset[mainset$cohort==cc,],st)
   for(j in 1:5){
    x<-14.6+7.2*(j-1);k<-kord[j];z<-if(nrow(s)>=10)mean(s[[k]])/sd(s[[k]])else NA_real_
    if(is.na(z)){boxg(x,y,6.95,2.72,paper);tx(x,y,"–",10.3,muted)}else{
     boxg(x,y,6.95,2.72,div12(z,.9));tx(x,y,fmt(z,2),10.35,if(abs(z)>.55)"white"else ink,.5,2)
    }
   }
  }
  d<-prim[prim$cohort==cc,];u<-d$HAAO;v<-d$QPRT
  l<-54.4+24.2*(i-1);rr<-l+19.4;bt<-14;tt<-36.5
  sc<-function(k){q<-pretty(range(c(k,0)),n=3);if(length(q)>5)q<-pretty(range(c(k,0)),n=2);q}
  u0<-sc(u);v0<-sc(v);X<-xx(l,rr,min(u0),max(u0));Yf<-xx(bt,tt,min(v0),max(v0))
  boxg((l+X(0))/2,(bt+Yf(0))/2,X(0)-l,Yf(0)-bt,"#E2F1EC")
  for(t in u0){ln(X(t),bt,X(t),tt,if(!t)muted else faint,1,if(!t)2 else 1);tx(X(t),bt-1.55,t,9.5,muted)}
  for(t in v0){ln(l,Yf(t),rr,Yf(t),if(!t)muted else faint,1,if(!t)2 else 1);tx(l-.65,Yf(t),t,9.3,muted,1)}
  pt(X(u),Yf(v),alpha1(col,.68),.88)
  tx((l+rr)/2,40,names12[cc],12,col,.5,2)
  tx((l+rr)/2,9.3,sprintf("Both lower   %d/%d",sum(u<0&v<0),length(v)),11,col,.5,2)
 }
 tx(1.3,2,"Each row vs Homeo.  Dash, fewer than 10 pairs.",9.8,muted,0)
 tx(74.8,5.9,"Horizontal axis     HAAO change (CPM)",10.6,ink,.5,2)
 tx(74.8,3,"Vertical axis          QPRT change (CPM)",10.6,ink,.5,2)
}
figOut(Figs,"Figure_1_State",fOne)


# ----- 09  f2 -----
# Program shifts, partial rank associations, observed cell proportions, and external context.
fTwo<-function(){
 mark(1,97,"a","Transcript programs in AD")
 mark(51,97,"b","Do paired changes covary?")
 ln(49.5,53.5,49.5,99,faint2,1)
 tx(1.2,93.2,"ADAM minus Homeo     /     log2(1 + summed CPM)",10.3,muted,0)
 tx(51.3,93.2,"Partial rank correlation across donors",10.5,muted,0)
 Yf<-xx(61,87,-.45,1.08)
 for(s in c(-.4,0,.4,.8,1)){
  ln(5.8,Yf(s),48,Yf(s),if(!s)ink else faint,1,if(!s)2 else 1)
  tx(4.85,Yf(s),sprintf("%.1f",s),9.7,muted,1)
 }
 for(i in 1:2){
  cc<-core[i];col<-coCol[cc];d<-prim[prim$cohort==cc,]
  x1<-11+21*(i-1);x2<-x1+10.7
  tx((x1+x2)/2,89.8,names12[cc],11.6,col,.5,2)
  for(j in seq_len(nrow(d)))ln(x1,Yf(d$Recognition[j]),x2,Yf(d$Lysosome[j]),alpha1(col,if(i==1).19 else .09),.8)
  ln(x1,Yf(mean(d$Recognition)),x2,Yf(mean(d$Lysosome)),ink,2)
  for(l in 1:2){
   k<-M[l];x<-c(x1,x2)[l];v<-d[[k]];u<-modres[modres$cohort==cc&modres$metric==k,]
   pt(x+(-1)^l*(.6+(seq_along(v)*.61803399)%%1*1.75),Yf(v),alpha1(col,.52),.7)
   pt(x,Yf(mean(v)),ink,1.45,18)
   tx(x,59,c("Receptors","Lysosome")[l],10,ink,.5,2);tx(x,56.45,fmt(u$avg,3),10.8,col,.5,2)
  }
  X<-72+18.2*(i-1)
  tx(X,89.8,names12[cc],11.6,col,.5,2)
  for(l in 1:2)tx(X+c(-4.45,4.45)[l],86.35,c("Rec.","Lys.")[l],10.3,muted)
  for(j in 1:5){
   k<-kord[j];y<-82-(j-1)*4.8
   if(i==1)gene12(51.3,y,k,11.4,0)
   for(l in 1:2){
    z<-mainA[mainA$cohort==cc&mainA$gene==k&mainA$program==M[l],"rho"]
    x<-X+c(-4.45,4.45)[l]
    boxg(x,y,8.6,4.45,div12(z,.35));tx(x,y,fmt(z,2),11.1,if(abs(z)>.22)"white"else ink,.5,2)
   }
  }
 }
 tx(51.4,58.9,"Rec.  Phagocytic receptors        Lys.  Lysosomal genes",10,muted,0)
 tx(51.4,55.95,sprintf("BH correction across 20 tests      Minimum q = %.3f",min(mainA$q)),10.6,ink,0,2)
 lineH(52.5)
 mark(1,49.4,"c","ADAM share of recovered microglia")
 mark(51,49.4,"d","Comparisons in other cohorts")
 ln(49.5,1.5,49.5,51,faint2,1)
 tx(1.25,45.5,"Cumulative distribution of donor-level proportions",10.4,muted,0)
 tx(51.35,45.5,"Mean state difference (CPM) across pathology groups",10.4,muted,0)
 for(i in 1:2){
  cc<-core[i];col<-coCol[cc];d<-mixD[mixD$cohort==cc&mixD$N>=20,]
  L<-5.4+(i-1)*22.1;R<-L+19.6;X<-xx(L,R,0,log1p(100));B<-18.8;T<-36.5;Yf<-xx(B,T,0,1)
  tx((L+R)/2,39.3,names12[cc],11.6,col,.5,2)
  for(s in c(0,.5,1)){
   ln(L,Yf(s),R,Yf(s),faint,1)
   if(i==1)tx(L-.7,Yf(s),s*100,9.7,muted,1)
  }
  for(s in c(0,2,10,30,100)){x<-X(log1p(s));tx(x,B-1.6,s,9.2,muted);ln(x,B,x,T,faint,.85)}
  for(l in 1:2){
   z<-sort(d$Apct[d$clin==l-1]);n<-length(z)
   curve1(X(log1p(c(0,rep(z,each=2),100))),Yf(rep((0:n)/n,each=2)),c(blue,rust)[l],1.7)
  }
  u<-abundance[abundance$cohort==cc&abundance$metric=="Apct",]
  tx((L+R)/2,11.15,sprintf("AD  %d    Control  %d",u$AD,u$normal),10.2,muted)
  tx((L+R)/2,8.15,paste0(fmt(u$beta,2)," pp     q ",q12(p.adjust(abundance$p,"BH")[abundance$cohort==cc&abundance$metric=="Apct"])),10.3,ink,.5,2)
 }
 legend12(3,42.5,blue,"Control");legend12(17,42.5,rust,"AD");tx(47.6,42.5,"Cumulative %",10,muted,1)
 tx(25.5,14.45,"ADAM share (%)    /    log(1 + %) axis",10.2,ink,.5,2)
 tx(1.25,3.5,"Adjusted AD minus control in percentage points (pp)",10,muted,0)
 # External results use a common, capped signed standardized-effect color scale.
 for(i in 1:3){
  cc<-c("MTG","DLPFC","GEO174")[i];u<-ext[ext$cohort==cc,];x<-68+12.45*(i-1)
  tx(x,41.45,names12[cc],10.6,ink,.5,2);tx(x,38.65,paste0("n = ",u$n[1]),10,muted)
  for(j in 1:5){
   k<-kord[j];y<-34.8-(j-1)*4.7;if(i==1)gene12(51.25,y,k,11.1,0)
   b<-u[u$metric==k,];v<-external[external$cohort==cc,k]
   z<-mean(v)/sd(v)
   boxg(x,y,12.15,4.4,div12(z,.75));tx(x,y,paste0(fmt(b$avg,1),if(b$q<.05)"*"else""),11,if(abs(z)>.48)"white"else ink,.5,2)
  }
 }
 tx(51.3,11.9,"SEA-AD   Micro-PVM_3-SEAAD vs Micro-PVM_2",10.2,ink,0)
 tx(51.3,9,"GSE174367   MG1 vs MG2",10.2,ink,0)
 tx(51.3,5.8,"Color reflects paired effect / SD.  * BH q < 0.05.",10,muted,0)
 tx(51.3,2.9,"Published states differ between datasets.",10,muted,0)
}
figOut(Figs,"Figure_2_Programs",fTwo)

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
 stopifnot(length(ids)==50,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_State.png","Figure_2_Programs.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_12_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_12_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_12_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 50 tables. Results written to ",out)
 invisible(out)
}
  main()
})
