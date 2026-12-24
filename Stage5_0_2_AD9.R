# AD9  |  R source only  |  A02
# Local input directory: AD9_Stage5_0_2/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_2.zip
# Archive SHA-256: a62d2d2dd7078756ec5470ce0a867cbbe5ccc1223c9e30094cc026555c2c7d06
# Original R SHA-256: f4dd548e95bac05c05ca7504f1fd57661bc5da5b0f1cbe1368cca3be4a613dc2
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9  | Stage 5.0.2  |  SEA-AD and PsychAD
# source("E:/AD9/Stage5_0_2_AD9.R", encoding="UTF-8")
# Standard R >= 4.3, with Cairo. Requires no network or R packages by default.
# The optional raw metadata verification is described in README_CN.txt.
local({
main<-function(){
 old<-options(stringsAsFactors=FALSE,OutDec=".",digits=12,warn=1,scipen=0)
 on.exit(options(old),add=TRUE)
 root<-Sys.getenv("AD9_ROOT","E:/AD9/")
 dir.create(root,showWarnings=FALSE,recursive=TRUE)
 stopifnot(dir.exists(root));root<-normalizePath(root,winslash="/")
 wd<-setwd(root);on.exit(setwd(wd),add=TRUE)
 proj<-file.path(root,"AD9_Stage5_0_2")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="95cafb8bc63e1e33128f1933716bea3b")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)

 mf<-read.csv(file.path(I,"MD5.csv"))
 stopifnot(all(grepl("^[A-Za-z0-9_]+[.](csv|zip)$",mf$file)),!anyDuplicated(mf$file))
 bad<-which(is.na(match(mf$md5,unname(tools::md5sum(file.path(I,mf$file))))))
 if(length(bad)||!identical(mf$md5,unname(tools::md5sum(file.path(I,mf$file)))))stop("Inputs changed. Use a fresh output root.")
 out<-file.path(proj,"Rebuild",format(Sys.time(),"%Y%m%d_%H%M%S"))
 while(dir.exists(out))out<-paste0(out,"_1")
 for(n in c("Results","Figures","Report","Audit"))dir.create(file.path(out,n),recursive=TRUE)
 O<-file.path(out,"Results");Figs<-file.path(out,"Figures");audit<-file.path(out,"Audit")

# Optional re-link from the same public metadata version. Needs original H5AD and XLSX files.
# The analysis is frozen. A disagreement triggers a stop instead of mixing versions.
relink<-function(rawdir){
 stopifnot(requireNamespace("readxl",quietly=TRUE),requireNamespace("hdf5r",quietly=TRUE))
 path<-function(n)file.path(rawdir,n)
 info<-read.csv(file.path(I,"Downloads.csv"));stopifnot(all(file.size(path(info$file))==info$bytes))
 stopifnot(all(unname(tools::md5sum(path(info$file[2:4])))==info$checksum[2:4]))
 book<-function(i,sheet)as.data.frame(readxl::read_excel(path(info$file[i]),sheet=sheet,guess_max=5000))
 dn<-book(2,1);pa0<-book(3,2);pa0<-pa0[pa0[["analysis region"]]=="Grey matter",]
 ID<-dn[["Donor ID"]];stopifnot(length(ID)==84,!anyDuplicated(ID))
 a<-read.csv(file.path(I,"SEA_metadata.csv"))
 original<-sort(ID,method="radix")[as.integer(sub("^S","",a$donor))]
 j<-match(original,ID);i<-match(paste(original,a$region),paste(pa0[[1]],pa0[[2]]))
 eq<-function(x,y) isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=1e-9))
 stopifnot(eq(dn[["PMI"]][j],a$pmi),eq(dn[["Age at Death"]][j],a$age),
    identical(tolower(dn[["Sex"]][j]),a$sex),eq(pa0[["percent 6e10 positive area"]][i],a$ab_pct),
    eq(pa0[["percent AT8 positive area"]][i],a$tau_pct))
 h<-hdf5r::H5File$new(path("MSSM.h5ad"),"r");on.exit(h$close_all())
 val<-function(n){
   v<-h[[paste0("obs/",n)]]
   if(inherits(v,"H5Group")){ix<-v[["codes"]][]+1L;stopifnot(min(ix)>0);v[["categories"]][][ix]}else v[]
 }
 id<-val("donor_id");ord<-sort(unique(id),method="radix")
 j<-match(ord,id);stopifnot(length(id)==4140453,length(ord)==1042)
 b<-read.csv(file.path(I,"MSSM_metadata.csv"));i<-j[as.integer(sub("^P","",b$donor))]
 stopifnot(eq(sub("[+]$","",as.character(val("Age")[i])),b$age),identical(tolower(val("sex")[i]),b$sex))
 message("Verified public donor metadata against the frozen covariates.")
}
if(nzchar(Sys.getenv("AD9_502_RAW")))relink(Sys.getenv("AD9_502_RAW"))
# Read a Stage 5.0.1 full Derived folder (or Inputs). Validate counts and factors
# on biological keys; library numbers can differ when the matrix reader changes.
check501<-function(folder,prefix){
 build<-function(dir){
   getx<-function(what)read.csv(file.path(dir,paste0(prefix,"_",what,".csv")),na.strings=c("","NA"))
   x<-getx("libraries");f<-getx("factors")
   z<-merge(x,f,by="id",sort=FALSE)
   k<-with(z,paste(scope,min_n,donor,region,assay,state))
   stopifnot(!anyDuplicated(k));z<-z[order(k,method="radix"),setdiff(names(z),"id")]
   rownames(z)<-NULL;z
 }
 stopifnot(isTRUE(all.equal(build(folder),build(I),tolerance=1e-7)))
 message("Stage 5.0.1 count and factor check passed for ",prefix)
}
up<-Sys.getenv("AD9_502_UPSTREAM","")
if(nzchar(up))for(pref in c("S","P"))check501(up,pref)

# Stage 5.0.1 supplies full-feature TMM factors for each comparison.
# Every zero is retained. The two states have a common prior per stratum.
rd<-function(n) read.csv(file.path(I,paste0(n,".csv")),na.strings=c("","NA"),check.names=FALSE)
put<-function(x,n,where=O)write.csv(x,file.path(where,paste0(n,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
join<-function(l){x<-do.call(rbind,unname(l));rownames(x)<-NULL;x}
bind<-function(x,f)join(lapply(x,f))
uniq<-function(x)length(unique(x))
key<-function(x)paste(x$donor,x$region,x$assay)
bucket<-function(x)paste(x$region,x$assay,sep="_")
scs<-c("SEA","MSSM_clean","MSSM_65")
genes<-c("KYNU","HAAO","KMO","AFMID","QPRT")
core<-setdiff(genes,"KMO")
g6<-c(genes,"NAMPT")
areas<-c("MEC","DFC","MTG")
A<-rd("02_Eligibility");B<-rd("05_Paired_gate");E<-rd("04_Expression_by_state")
s<-rd("S_libraries");s$older<-NA
m<-rbind(s,rd("P_libraries"))
fac<-rbind(rd("S_factors"),rd("P_factors"))
fac<-fac[fac$scope%in%scs,]
stopifnot(!anyDuplicated(m$id),!anyDuplicated(fac[c("scope","min_n","id")]),all(fac$id%in%m$id))
ms<-rd("SEA_metadata");mp<-rd("MSSM_metadata")
mp$region<-"DLPFC";mp$pmi<-mp$ab_pct<-mp$tau_pct<-NA_real_
meta<-rbind(ms,mp);stopifnot(!anyDuplicated(meta[c("donor","region")]))
d<-m[match(fac$id,m$id),]
idx<-match(paste(d$donor,d$region),paste(meta$donor,meta$region))
stopifnot(!anyNA(idx))
d<-cbind(fac[,c("scope","min_n","tmm")],d,meta[idx,c("age","sex","pmi","ab_pct","tau_pct")])
d$male<-as.numeric(d$sex=="male");d$AD<-ifelse(d$scope=="SEA",NA_real_,as.numeric(d$group=="AD_only"))
d$cell<-bucket(d);d$L<-d$lib*d$tmm
stopifnot(all(d$L>0),all(d$n>=d$min_n),all(d$sex%in%c("male","female")),!anyNA(d$age),
          all(with(subset(d,scope=="SEA"),ab==is.finite(ab_pct)&tau==is.finite(tau_pct))),
          all(with(subset(d,scope!="SEA"),older==(age>=65))))
baseCols<-c("scope","min_n","donor","region","assay","cell","group","AD","age","sex","male","pmi","ab_pct","tau_pct")
make<-function(sc,k=20,allstate=FALSE,prior=2,raw=FALSE,det=FALSE){
 z<-d[d$scope==sc & d$min_n==k,]
 if(raw)z$L<-z$lib
 if(allstate){
    a<-z[z$state=="All",];u<-ave(a$L,a$cell,FUN=mean)
    b<-a[,baseCols];b$n<-a$n;b$L<-a$L;b$depth<-log2(a$lib/a$n);b$yield<-log2(a$n)
    for(g in g6)b[[g]]<-if(det)100*a[[paste0("pos_",g)]]/a$n else
       log2(1e6*(a[[paste0("umi_",g)]]/a$L+prior/u)/(1+2*prior/u))
 }else{
    a<-z[z$state=="MG0",];t<-z[z$state=="MG2",];stopifnot(setequal(key(a),key(t)),!anyDuplicated(key(a)),!anyDuplicated(key(t)))
    t<-t[match(key(a),key(t)),];stopifnot(all(a$donor==t$donor),all(a$group==t$group))
    u<-ave((a$L+t$L)/2,a$cell,FUN=mean)
    b<-a[,baseCols];b$n0<-a$n;b$n2<-t$n;b$L0<-a$L;b$L2<-t$L
    b$depth<-log2((t$lib/t$n)/(a$lib/a$n));b$yield<-log2(t$n/a$n)
    b$conf0<-a$confident/a$n;b$conf2<-t$confident/t$n
    for(g in g6){
      field<-paste0("umi_",g);pos<-paste0("pos_",g)
      b[[g]]<-if(det)100*(t[[pos]]/t$n-a[[pos]]/a$n) else
         log2((t[[field]]/t$L+prior/u)/(a[[field]]/a$L+prior/u))
    }
 }
 counts<-A[A$scope==sc & A$min_n==k,]
 stopifnot(all(as.numeric(table(factor(b$cell,levels=bucket(counts))))==counts[[if(allstate)"overall" else "paired"]]))
 b[order(b$donor,b$cell,method="radix"),]
}
sea<-make("SEA");sa<-make("SEA",allstate=TRUE);pm<-make("MSSM_clean");pa<-make("MSSM_clean",allstate=TRUE)
mec<-subset(sea,region=="MEC" & assay=="10Xv3.1")
stopifnot(nrow(sea)==197,uniq(sea$donor)==53,nrow(pm)==104,nrow(pa)==596,nrow(mec)==36,nrow(sa)==596,
 sum(is.finite(sea$ab_pct))==187,sum(pm$AD)==58,sum(pa$AD)==337)
put(sea,"01_SEA_deltas");put(pm,"02_MSSM_deltas");put(rbind(sa,pa),"03_Overall")
# Collapse across assays within a region, then across regions. Never count nuclei as people.
collapseS<-function(b){
 inner<-aggregate(b[g6],b[c("donor","region")],median)
 z<-aggregate(inner[g6],inner["donor"],median)
 z$regions<-as.numeric(table(factor(inner$donor,levels=z$donor)))
 z
}
sdon<-collapseS(sea);put(sdon,"04_SEA_donor")
sun<-rd("Sun_MG2")
for(g in c("KYNU","NAMPT")){
  u<-2/mean(c(sun$L0,sun$L1));pre<-substr(g,1,1)
  sun[[g]]<-log2((sun[[paste0(pre,1)]]/sun$L1+u)/(sun[[paste0(pre,0)]]/sun$L0+u))
}
stopifnot(sum(sun$KYNU<0)==70,nrow(sun)==113,abs(median(sun$KYNU)+.1217761768)<1e-8)
# Distribution-free, conservative 95% median CI. For n<6 the finite endpoints cannot cover 95%.
summary1<-function(v){
 stopifnot(all(is.finite(v)));n<-length(v);l<-sum(v<0);h<-sum(v>0);b<-l+h
 t<-if(b)binom.test(l,b,.5)else list(conf.int=c(NA,NA),p.value=NA)
 q<-if(n)quantile(v,c(.25,.5,.75),names=FALSE) else rep(NA,3)
 j<-if(n)qbinom(.025,n,.5) else 0
 w<-sort(v)
 data.frame(n=n,lower=l,higher=h,ties=n-b,median=q[2],q1=q[1],q3=q[3],
   med_lo=if(j)w[j] else NA,med_hi=if(j)w[n-j+1] else NA,
   frac_lower=if(b)l/b else NA,frac_lo=t$conf.int[1],frac_hi=t$conf.int[2],p=t$p.value)
}
adj<-function(v,how="BH"){
 ok<-is.finite(v);r<-p.adjust(replace(v,!ok,1),how);r[!ok]<-NA_real_;r
}
ss<-function(x,g,lab) data.frame(set=lab,gene=g,summary1(x[[g]]))
prim<-rbind(ss(sdon,"KYNU","SEA"),ss(pm,"KYNU","MSSM"))
prim$holm2<-adj(prim$p,"holm");prim$support<-prim$holm2<.05&prim$median<0&prim$lower>prim$higher
put(prim,"05_KYNU_primary")
ref<-rbind(ss(sun,"KYNU","Sun"),ss(sun,"NAMPT","Sun"));put(ref,"06_Sun_reference")
M<-bind(genes,function(g)ss(mec,g,"MEC"));M$q<-adj(M$p)
N<-rbind(ss(sdon,"NAMPT","SEA"),ss(pm,"NAMPT","MSSM"),ss(mec,"NAMPT","MEC"));N$q<-adj(N$p)
bg<-subset(B,scope=="SEA"&min_n==20&gene%in%genes)
Rtab<-bind(seq_len(nrow(bg)),function(i){
 z<-bg[i,];sub<-sea[sea$cell==bucket(z),]
 info<-summary1(sub[[z$gene]]);stopifnot(z$n==info$n)
 ok<-z$n>=10&&isTRUE(z$pass)
 if(!ok)info$p<-NA_real_
 data.frame(region=z$region,assay=z$assay,gene=z$gene,both=z$both_above,eligible=ok,info)
})
Rtab$q<-adj(Rtab$p)
tri<-subset(sea,assay=="10Xv3.1"&region%in%areas)
common<-Reduce(intersect,lapply(areas,function(s)tri$donor[tri$region==s]))
stopifnot(length(common)==16)
H<-bind(genes,function(g){
 mat<-sapply(areas,function(s){j<-tri[tri$region==s,];j[[g]][match(common,j$donor)]})
 eligible<-all(Rtab$eligible[Rtab$assay=="10Xv3.1"&Rtab$gene==g])
 tst<-friedman.test(mat)
 data.frame(gene=g,n=length(common),eligible=eligible,MEC=median(mat[,1]),DFC=median(mat[,2]),MTG=median(mat[,3]),
    W=unname(tst$statistic)/(2*length(common)),p=if(eligible)tst$p.value else NA)
})
H$q<-adj(H$p)

# Sandwich inference for a prespecified single coefficient. Weighted row scores
# are summed within donors before taking their squared lengths (CR1).
estimate<-function(dat,terms,cluster=FALSE){
 Z<-model.matrix(reformulate(c("exposure",terms)),dat)
 stopifnot(nrow(Z)==nrow(dat),!anyNA(Z),!anyNA(dat$y))
 n<-nrow(Z);G<-uniq(dat$donor)
 wt<-if(cluster)1/as.numeric(table(dat$donor)[dat$donor]) else rep(1,n)
 x<-Z*sqrt(wt);y<-dat$y*sqrt(wt)
 a<-lm.fit(x,y);j<-sort(a$qr$pivot[seq_len(a$rank)])
 stopifnot(2L%in%j)
 x<-x[,j,drop=FALSE];k<-ncol(x);inv<-chol2inv(chol(crossprod(x)))
 proj<-x%*%inv;influ<-as.numeric(proj[,2])*a$residuals
 if(cluster){
    df<-G-1;v<-sum(rowsum(influ,dat$donor)^2)*(G/(G-1))*(n-1)/(n-k)
 }else{
    df<-n-k;hat<-rowSums(proj*x);stopifnot(max(hat)<.99999)
    v<-sum((influ/(1-hat))^2)
 }
 be<-unname(a$coefficients[2]);se<-sqrt(v);t<-qt(.975,df)
 data.frame(rows=n,donors=G,rank=k,df=df,beta=be,se=se,lo=be-t*se,hi=be+t*se,p=2*pt(-abs(be/se),df))
}
# Match local quantitative pathology to the identical brain region.
# The fixed layer is region by assay, and a donor has total weight one.
pat<-function(g,measure,endpoint,fit){
 pair<-endpoint=="Delta";q<-if(pair)sea else sa
 gate<-if(pair)subset(B,scope=="SEA"&min_n==20&gene==g) else subset(E,scope=="SEA"&min_n==20&state=="All"&gene==g)
 z<-q[q$cell%in%bucket(gate[gate$pass%in%TRUE,]) & is.finite(q[[measure]]),]
 z<-z[ave(z$age,z$cell,FUN=length)>=10,]
 if(fit=="MEC")z<-z[z$region=="MEC",]
 z$exposure<-ave(z[[measure]],z$cell,FUN=function(a)as.numeric(scale(rank(a,ties.method="average"))))
 z$y<-z[[g]]
 terms<-c("age","male","pmi")
 if(fit!="MEC")terms<-c(terms,"factor(cell)")
 if(fit=="Technical")terms<-c(terms,"depth","yield")
 if(fit=="Within"){
    z<-z[ave(z$age,z$donor,FUN=length)>=2,]
    terms<-c("factor(cell)","factor(donor)")
 }
 data.frame(gene=g,endpoint=endpoint,pathology=if(measure=="ab_pct")"6E10" else "AT8",
    model=fit,combinations=uniq(z$cell),regions=uniq(z$region),estimate(z,terms,fit!="MEC"),
    sets=paste(sort(unique(z$cell),method="radix"),collapse=";"))
}
ph<-bind(c("Delta","All"),function(endpoint)bind(core,function(g)bind(c("ab_pct","tau_pct"),
   function(measure)bind(c("Main","Within","MEC","Technical"),function(fit)pat(g,measure,endpoint,fit)))))
PT<-subset(ph,model=="Main");PT$q<-adj(PT$p)
put(subset(ph,model!="Main"),"15_Pathology_checks")
# Primary diagnosis coefficient on Delta = mean state difference in AD minus controls.
psych<-function(fit,endpoint,g){
 dataset<-if(endpoint=="Delta")pm else pa
 if(fit=="Age65")dataset<-if(endpoint=="Delta")pm65 else pa65
 z<-dataset;z$exposure<-z$AD;z$y<-z[[g]]
 terms<-c("age","male")
 if(fit=="Quadratic"){z$age2<-(z$age-80)^2;terms<-c(terms,"age2")}
 if(fit=="Technical")terms<-c(terms,"depth","yield")
 if(fit=="Crude")terms<-NULL
 data.frame(gene=g,endpoint=endpoint,model=fit,controls=sum(z$AD==0),AD=sum(z$AD==1),
      control_median=median(z$y[z$AD==0]),AD_median=median(z$y[z$AD==1]),estimate(z,terms))
}
pm65<-make("MSSM_65");pa65<-make("MSSM_65",allstate=TRUE)
dg<-bind(c("Main","Age65","Technical","Quadratic","Crude"),function(fit)
 rbind(bind(core,function(g)psych(fit,"All",g)),bind(c("KYNU","NAMPT"),function(g)psych(fit,"Delta",g))))
DI<-subset(dg,model=="Main");DI$q<-adj(DI$p)
put(subset(dg,model!="Main"),"16_Diagnosis_checks")
# Spearman rank correlation, asymptotic two-sided t test.
# The adjusted sensitivity is a Pearson correlation on rank residuals.
cor1<-function(z,g,set){
 x<-rank(z[[g]]);y<-rank(z$NAMPT);n<-nrow(z)
 u<-cor.test(z[[g]],z$NAMPT,method="spearman",exact=FALSE)
 des<-model.matrix(if(set=="MEC")~age+male+pmi+depth+yield else ~age+male+AD+depth+yield,z)
 fit<-lm.fit(des,cbind(x,y));r<-cor(fit$residuals)[1,2];df<-n-fit$rank-1
 data.frame(set=set,gene=g,n=n,rho=unname(u$estimate),p=u$p.value,
     adj_rho=r,adj_p=2*pt(-abs(r)*sqrt(df/(1-r^2)),df),ties_x=n-uniq(x))
}
C<-rbind(bind(genes,function(g)cor1(mec,g,"MEC")),cor1(pm,"KYNU","MSSM_Delta"),
         bind(core,function(g)cor1(pa,g,"MSSM_All")))
C$q<-adj(C$p);C$adj_q<-adj(C$adj_p)
# Combine exploratory families. Duplicate entries are intentional for the
# 110-position sensitivity; their family-specific q values remain separate.
tab<-list("07_MEC"=M,"08_Regions"=Rtab,"09_Friedman"=H,"10_NAMPT"=N,"11_Pathology"=PT,
          "12_MSSM_AD"=DI,"13_NAMPT_links"=C)
pvals<-unlist(lapply(tab,function(x)x$p),use.names=FALSE)
stopifnot(length(pvals)==110)
q110<-adj(pvals);ix<-0
for(nm in names(tab)){
 sub<-tab[[nm]];sub$q110<-q110[ix+seq_len(nrow(sub))];ix<-ix+nrow(sub)
 tab[[nm]]<-sub;put(sub,nm)
}
census<-function(z,set){
 bind(sort(unique(z$group)),function(group){
  v<-z[z$group==group,];v<-v[!duplicated(v$donor),]
  data.frame(set=set,group=group,n=nrow(v),min_age=min(v$age),median_age=median(v$age),max_age=max(v$age),
    age65=sum(v$age>=65),female=sum(!v$male),male=sum(v$male))
 })
}
put(rbind(census(sea,"SEA_pair"),census(sa,"SEA_all"),census(mec,"MEC_pair"),census(pm,"MSSM_pair"),
          census(pa,"MSSM_all"),census(pm65,"MSSM_pair65"),census(pa65,"MSSM_all65")),"14_Design")

# Prespecified checks. No significance-based selection.
diag1<-function(tag,sea,pm){
 x<-subset(sea,region=="MEC" & assay=="10Xv3.1")
 data.frame(spec=tag,rbind(ss(collapseS(sea),"KYNU","SEA"),ss(pm,"KYNU","MSSM"),
       bind(genes,function(g)ss(x,g,"MEC"))))
}
diag2<-function(tag,...){diag1(tag,make("SEA",...),make("MSSM_clean",...))}
checks<-rbind(diag1("Main",sea,pm),diag2("MIN10",k=10),diag2("MIN50",k=50),
 diag2("Prior0.5",prior=.5),diag2("Prior5",prior=5),diag2("No_TMM",raw=TRUE),
 diag2("Detected_pct_points",det=TRUE),data.frame(spec="Age65",ss(pm65,"KYNU","MSSM")))
put(checks,"17_Sensitivity")
loro<-rbind(bind(sort(unique(sea$region),method="radix"),function(k)ss(collapseS(sea[sea$region!=k,]),"KYNU",paste0("omit_",k))),
 bind(unique(sea$assay),function(k)ss(collapseS(sea[sea$assay==k,]),"KYNU",paste0("only_",k))),
 ss(sdon[sdon$regions>1,],"KYNU","two_or_more_regions"),
 ss(sdon[sdon$regions==1,],"KYNU","one_region"))
put(loro,"18_SEA_coverage_checks")
joint<-function(z,lab){
 a<-z$KYNU;b<-z$NAMPT;keep<-a!=0&b!=0;lo<-a[keep]<0;up<-b[keep]>0;n<-sum(keep)
 data.frame(set=lab,n=n,ties=sum(!keep),KYNU_down_NAMPT_up=sum(lo&up),both_up=sum(!lo&up),
            both_down=sum(lo&!up),KYNU_up_NAMPT_down=sum(!lo&!up),
            expected=sum(lo)*sum(up)/n,rho=cor(a,b,method="spearman"),
            fisher_p=fisher.test(table(factor(lo,levels=c(FALSE,TRUE)),factor(up,levels=c(FALSE,TRUE))))$p.value)
}
jt<-rbind(joint(sun,"Sun"),joint(sdon,"SEA"),joint(mec,"MEC"),joint(pm,"MSSM"))
put(jt,"19_Joint_directions")
# Post hoc stress tests of cross-gene association. These do not replace Table 13.
# No diagnosis-specific comparison is inferred from subgroup correlation.
addmix<-function(z){
 a<-m[m$state=="All",];i<-match(key(z),key(a))
 for(s0 in c("MG0","MG2")){
   v<-m[m$state==s0,];n<-v$n[match(key(z),key(v))];n[is.na(n)]<-0
   z[[s0]]<-n/a$n[i]
 }
 stopifnot(!anyNA(z$MG2),all(z$MG2+z$MG0<1.000001))
 z
}
# SEA: rank inside each assay/region, average ranks across assays then regions for each donor.
# Match all-state comparisons to the two genes' common eligible strata.
seaRank<-function(z,g){
 em<-subset(E,scope=="SEA"&min_n==20&state=="All"&pass&n>=10)
 z<-z[z$cell%in%intersect(bucket(em[em$gene==g,]),bucket(em[em$gene=="NAMPT",])),]
 for(k in c(g,"NAMPT","depth","yield","MG0","MG2")){
   z[[k]]<-ave(z[[k]],z$cell,FUN=function(x)(rank(x)-.5)/length(x))
 }
 cols<-c(g,"NAMPT","depth","yield","MG0","MG2")
 y<-aggregate(z[cols],z[c("donor","region")],mean)
 w<-aggregate(y[cols],y["donor"],mean)
 cbind(w,z[match(w$donor,z$donor),c("age","male","pmi","group")])
}
check_coup<-function(z,g,lab,method="TMM"){
 if(lab=="SEA")z<-seaRank(z,g)
 X<-if(lab=="SEA")model.matrix(~age+male+pmi+factor(group)+depth+yield+MG0+MG2,z) else
  model.matrix(~age+male+AD+depth+yield+MG0+MG2,z)
 a<-rank(z[[g]]);b<-rank(z$NAMPT)
 f<-lm.fit(X,cbind(a,b));r<-cor(f$residuals)[1,2];df<-nrow(z)-f$rank-1
 data.frame(set=lab,method=method,gene=g,n=nrow(z),rho=cor(a,b),partial_r=r,
            p=2*pt(-abs(r)*sqrt(df/(1-r*r)),df))
}
post<-bind(c("TMM","Detection","RawCPM"),function(mode){
 a<-addmix(make("SEA",allstate=TRUE,det=mode=="Detection",raw=mode=="RawCPM"))
 b<-addmix(make("MSSM_clean",allstate=TRUE,det=mode=="Detection",raw=mode=="RawCPM"))
 bind(core,function(g)rbind(check_coup(a,g,"SEA",mode),check_coup(b,g,"MSSM",mode)))
})
post$q24<-adj(post$p);put(post,"20_Posthoc_composition")
strats<-bind(c("Control","AD_only"),function(k)bind(core,function(g)check_coup(subset(addmix(pa),group==k),g,k)))
strats$q8<-adj(strats$p);put(strats,"21_Posthoc_by_diagnosis")
put(rbind(ss(subset(pm,AD==0),"KYNU","Control"),ss(subset(pm,AD==1),"KYNU","AD_only"),
 ss(subset(pm65,AD==0),"KYNU","Control_65"),ss(subset(pm65,AD==1),"KYNU","AD_only_65")),"22_MSSM_strata")
# Diagnostic of the contrast pattern without changing the two-test primary family.
xx<-data.frame(set=c("SEA","MSSM"),down=prim$lower,up=prim$higher)
fi<-fisher.test(as.matrix(xx[,2:3]))
put(data.frame(OR_SEA_vs_MSSM=unname(fi$estimate),ci_lo=fi$conf.int[1],ci_hi=fi$conf.int[2],p=fi$p.value,
 note="Post_hoc_different_regions_and_aggregation"),"23_Posthoc_direction")
# Post hoc differential slopes. Common rank standardization, HC3 interaction.
ixAD<-bind(core,function(g){
 z<-addmix(pa)
 z$y<-as.numeric(scale(rank(z$NAMPT)));z$gx<-as.numeric(scale(rank(z[[g]])))
 z$exposure<-z$gx*z$AD
 data.frame(gene=g,estimate(z,c("gx","AD","age","male","depth","yield","MG0","MG2")))
})
ixAD$q4<-adj(ixAD$p)
put(ixAD,"24_Posthoc_NAMPT_interactions")
resid_plot<-function(z,lab){
 z<-addmix(z)
 if(lab=="SEA")z<-seaRank(z,"AFMID")
 X<-if(lab=="SEA")model.matrix(~age+male+pmi+factor(group)+depth+yield+MG0+MG2,z) else
     model.matrix(~age+male+AD+depth+yield+MG0+MG2,z)
 rk<-scale(lm.fit(X,cbind(rank(z$AFMID),rank(z$NAMPT)))$residuals)
 stopifnot(abs(cor(rk[,1],rk[,2])-subset(post,method=="TMM"&gene=="AFMID"&set==lab)$partial_r)<1e-10)
 data.frame(set=lab,donor=z$donor,x=rk[,1],y=rk[,2])
}
dots<-rbind(resid_plot(sa,"SEA"),resid_plot(pa,"MSSM"))
put(dots,"25_AFMID_plot")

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
 pal<-grDevices::colorRampPalette(c("#245589","#74ACC9","#E7F0F4","#FCFCFA","#FAE2D8","#DF8C65","#AD3E26"))(201)
 pal[pmax(1,pmin(201,101+round(z/width*100)))]
}
pt<-function(x,y,col,r=.75,pch=16){
 grid::grid.points(x/100,y/100,default.units="npc",pch=pch,size=grid::unit(r*2.55,"mm"),gp=grid::gpar(col=col,fill=col,lwd=1))
}
curve1<-function(x,y,col,w=1.5){
 grid::grid.lines(x/100,y/100,gp=grid::gpar(col=col,lwd=w))
}
dots1<-function(v,fx,y,mag=1,col=teal){
 # Deterministic collision avoidance shifts y only.
 u<-sort(v);x<-fx(u);z<-numeric(length(x))
 for(i in seq_along(x)){
   prev<-seq_len(i-1);tr<-c(0,as.vector(rbind(1:80,-(1:80))))
   z[i]<-tr[which(!tr%in%z[prev][abs(x[prev]-x[i])<.71*mag])[1]]
 }
 pt(x,y+z*min(.72*mag,2.10/max(abs(z),1)),grDevices::adjustcolor(col,.58),.86*mag)
}
fig1<-function(){
 mark(.5,97.7,"a","Within-donor KYNU expression across cohorts")
 tx(99,97.7,"MG2 minus MG0",12,muted,1,2)
 tx(1,93.6,"Cohort",11,muted,0,2);tx(39,93.6,"Paired difference  (log2 CPM)",11,muted,.5,2)
 tx(68.5,93.6,"Median",11,muted,.5,2);tx(80,93.6,"MG2 lower",11,muted,.5,2);tx(93.5,93.6,"Holm P",11,muted,.5,2)
 fx<-xx(15,61,-2.3,1.35)
 for(k in seq(-2,1,.5)){
   ln(fx(k),72.6,fx(k),91.7,if(k==0)muted else faint,if(k==0)1.5 else .85,if(k==0)2 else 1)
   tx(fx(k),71.2,k,10.6,muted)
 }
 for(i in 1:3){
   v<-list(sun,sdon,pm)[[i]]$KYNU;y<-c(88.6,82,75.4)[i];cl<-c("#748795",teal,blue)[i]
   tx(1,y,c("Sun PFC","SEA-AD","MSSM")[i],12.7,cl,0,2)
   dots1(v,fx,y+.65,.86,cl);q<-quantile(v,c(.25,.5,.75))
   ln(fx(q[1]),y-1.8,fx(q[3]),y-1.8,cl,4.3);pt(fx(q[2]),y-1.8,ink,1.24,18)
   tx(68.5,y,fmt(q[2]),12.2,cl,.5,2);tx(80,y,paste(sum(v<0),length(v),sep="/"),12,ink,.5,2)
   tx(93.5,y,if(i==1)"Reference" else pp(prim$holm2[i-1]),11.3,if(i==2)teal else muted,.5,if(i==2)2 else 1)
 }
 tx(1,68.55,"One point per donor. Bars span the IQR and diamonds mark medians. Sun is the discovery cohort.",10.4,muted,0)
 ln(.5,66.55,99.5,66.55)
 mark(.5,64,"b","KYNU by brain region and donor in SEA-AD")
 tx(99.2,64,"197 pairs from 53 donors",12,muted,1,2)
 a<-Rtab[Rtab$gene=="KYNU",]
 a<-a[order(match(a$assay,c("10Xv3.1","10xV3.1_HT","10xMulti")),-a$n,a$region,method="radix"),]
 ord<-sdon$donor[order(sdon$KYNU)];cp<-seq(17,79.1,length.out=53)
 tx(.9,60.55,"Assay",10.6,muted,0,2);tx(11.4,60.55,"Region",10.6,muted,.5,2)
 tx(48,60.55,"Donors ordered by median KYNU difference",10.7,muted,.5,2)
 tx(84,60.55,"n",11,muted,.5,4);tx(94,60.55,"Median",10.6,muted,.5,2)
 for(i in seq_len(nrow(a))){
    y<-58.1-(i-1)*1.84;set<-a[i,];z<-sea[sea$cell==bucket(set),]
    if(i%in%c(1,4,7))tx(.9,y,c("v3.1","v3.1 HT","Multi")[match(i,c(1,4,7))],10.3,muted,0,2)
    if(i%in%c(4,7))ln(.9,y+.92,99,y+.92,"#94A9B2",.8)
    tx(11.4,y,set$region,10.6,ink,.5,2)
    vals<-z$KYNU[match(ord,z$donor)]
    boxg(cp,y,1.12,1.66,ifelse(is.na(vals),"#E3EBEF",dive(vals)))
    tx(84,y,set$n,10.6);tx(94,y,if(set$n)fmt(set$median)else "--",10.6,if(!set$n)muted else if(set$median<0)blue else rust,.5,2)
 }
 tx(1,33.4,"MG2 lower",10.6,blue,0,2)
 boxg(seq(13.3,28.3,length.out=81),33.4,.201,1.22,dive(seq(-.6,.6,length.out=81)))
 tx(30,33.4,"MG2 higher",10.6,rust,0,2)
 tx(45,33.4,"Scale capped at +/-0.6 log2 CPM",10.3,muted,0)
 boxg(76.6,33.4,1.8,1.4,"#E3EBEF");tx(78.8,33.4,"No eligible pair",10.3,muted,0)
 ln(.5,31.3,99.5,31.3);ln(58.5,.7,58.5,30.2)
 mark(.5,28.5,"c","Five genes in MEC");tx(57,28.5,"36 pairs",11.8,muted,1,2)
 fx<-xx(10,39.8,-4,3)
 tx(1,25,"Gene",10.4,muted,0,2);tx(25,25,"Difference",10.5,muted,.5,2)
 tx(44.3,25,"Median",10.5,muted,.5,2);tx(53.8,25,"BH q",10.5,muted,.5,2)
 for(k in c(-4,-2,0,2)){
   ln(fx(k),4,fx(k),23.5,if(k==0)muted else faint,1,if(k==0)2 else 1)
   tx(fx(k),2.7,k,10.3,muted)
 }
 for(i in 1:5){
    y<-21.6-(i-1)*3.85;cl<-if(i==1)teal else blue
    tx(1,y,genes[i],11.6,if(i==1)teal else ink,0,4)
    v<-mec[[genes[i]]];q<-quantile(v,c(.25,.5,.75));dots1(v,fx,y+.1,.58,cl)
    ln(fx(q[1]),y,fx(q[3]),y,cl,3.1);pt(fx(q[2]),y,ink,1.12,18)
    tx(44.3,y,fmt(q[2]),10.9,ink);tx(53.8,y,pp(M$q[i]),10.9,cl,.5,if(i==1)2 else 1)
 }
 tx(1,1,"MG2 minus MG0 (log2 CPM). BH correction across five genes.",9.9,muted,0)
 mark(60,28.5,"d","Sensitivity to nuclear yield")
 x<-c(68.5,80,91.5);yf<-xx(7,21.5,.4,.9)
 for(v in seq(.4,.9,.1)){
   ln(66,yf(v),98.7,yf(v),if(v==.5)muted else faint,1,if(v==.5)2 else 1)
   tx(65,yf(v),round(v*100),10.2,muted,1)
 }
 for(h in 1:2){
   r<-checks[checks$set==c("SEA","MSSM")[h]&checks$spec%in%c("MIN10","Main","MIN50"),]
   r<-r[match(c("MIN10","Main","MIN50"),r$spec),];cl<-c(teal,blue)[h];y<-yf(r$frac_lower)
   curve1(x,y,cl,2.4);pt(x,y,cl,1.32,if(h==1)16 else 18)
   tx(x,y+if(h==1)1.9 else c(-3.6,-2.6,-2.25),paste0(r$lower,"/",r$n),10,cl,.5,2)
 }
 tx(60.7,25,"MG2 lower (%)",10.4,muted,0,2)
 tx(84.4,25,"SEA-AD",10.5,teal,.5,2);tx(95,25,"MSSM",10.5,blue,.5,2)
 tx(x,5.2,c(10,20,50),10.9,ink,.5,2);tx(82,2.7,"Minimum nuclei per state",10.3,muted)
 tx(60.7,1,"Dashed line at 50%. Labels show donor counts.",9.8,muted,0)
}
figOut(Figs,"Figure_1_KYNU",fig1)
# Separate scales are used for pathology coefficients, diagnosis effects and correlations.
fig2<-function(){
 mark(.5,97.6,"a","SEA-AD local pathology")
 mark(49.6,97.6,"b","MSSM diagnosis contrasts")
 ln(48.4,70,48.4,99.2)
 tx(.9,94,"Expression per SD of local pathology rank",11,muted,0)
 tx(50,94,"Age- and sex-adjusted AD minus control",11,muted,0)
 tx(19.3,90.7,"MG2 minus MG0",11.3,ink,.5,2);tx(37.8,90.7,"All states",11.3,ink,.5,2)
 xp<-c(15,23.6,33.5,42.1)
 tx(xp,88,rep(c("6E10","AT8"),2),10.6,muted,.5,2)
 for(i in 1:4){
   y<-85-(i-1)*3.45
   tx(.9,y,core[i],11.8,ink,0,4)
   v<-PT$beta[PT$gene==core[i]]
   boxg(xp,y,8.3,3.22,dive(v,.16))
   tx(xp,y,fmt(v),10.8,ifelse(abs(v)>.101,"white",ink),.5,2)
 }
 tx(.9,71.6,"16 tests",10.6,muted,0,2)
 tx(46.6,71.6,paste0("Smallest BH q = ",pp(min(PT$q))),10.8,ink,1,2)
 tx(50,90.7,"Outcome",10.8,muted,0,2);tx(78,90.7,"Estimate and 95% CI",10.8,muted,.5,2);tx(96,90.7,"BH q",10.8,muted,.5,2)
 fx<-xx(64,91.5,-.21,.51)
 for(v in c(-.2,0,.2,.4)){
  ln(fx(v),74.8,fx(v),89,if(v==0)muted else faint,1,if(v==0)2 else 1)
  tx(fx(v),73.65,v,10,muted)
 }
 for(i in 1:6){
   y<-87.7-(i-1)*2.2-ifelse(i>4,1,0);cl<-if(i<=4)teal else blue
   tx(50,y,DI$gene[i],11.1,cl,0,4)
   ln(fx(DI$lo[i]),y,fx(DI$hi[i]),y,cl,2.2);pt(fx(DI$beta[i]),y,cl,1.22,if(i<=4)16 else 18)
   tx(96,y,pp(DI$q[i]),10.8,ink)
 }
 ln(50,79.55,99,79.55)
 pt(51,71.2,teal,1.08);tx(52.7,71.2,"All states  (596)",10.4,teal,0,2)
 pt(73,71.2,blue,1.27,18);tx(74.7,71.2,"MG2 minus MG0  (104)",10.4,blue,0,2)
 ln(.5,68.6,99.5,68.6)
 mark(.5,66,"c","AFMID and NAMPT across donors")
 tx(99.2,66,"All states    /    Post hoc analysis",11.5,muted,1,2)
 for(i in 1:2){
   p0<-if(i==1)6.9 else 56.7
   f<-xx(p0,p0+35,-3.5,3.5);fy<-xx(32.4,56.2,-3.5,3.5)
   lab<-c("SEA","MSSM")[i];cl<-c(teal,blue)[i]
   z<-subset(dots,set==lab);bb<-subset(post,method=="TMM"&set==lab&gene=="AFMID")
   tx(p0,62.55,paste0(if(i==1)"SEA-AD" else "MSSM","   n = ",nrow(z)),12.5,cl,0,2)
   tx(p0+40.5,62.55,paste0("Partial r = ",fmt(bb$partial_r)),11.8,cl,1,2)
   for(k in -3:3){
     ln(f(k),32.4,f(k),56.2,if(k==0)"#ABBCC6"else faint,1,if(k==0)2 else 1)
     ln(p0,fy(k),p0+35,fy(k),if(k==0)"#ABBCC6"else faint,1,if(k==0)2 else 1)
     tx(f(k),31,k,9.9,muted);tx(p0-1.2,fy(k),k,9.9,muted,1)
   }
   # Marginal bar lengths are relative to each axis' peak bin.
   for(nm in c("x","y")){
     hist1<-hist(z[[nm]],breaks=seq(-3.5,3.5,by=.35),plot=FALSE)
     b<-hist1$counts/max(hist1$counts);a<-hist1$mids
     if(nm=="x")boxg(f(a),56.6+b*1.71,1.59,3.42*b,adjustcolor(cl,.67))
     else boxg(p0+35.5+2.05*b,fy(a),4.10*b,1.06,adjustcolor(cl,.67))
   }
   pt(f(z$x),fy(z$y),adjustcolor(cl,if(i==1).65 else .27),if(i==1)1.06 else .84)
   curve1(f(range(z$x)),fy(range(z$x)*bb$partial_r),ink,2.1)
   tx(p0+17.5,28.7,"AFMID residual rank (SD)",10.8,ink,.5,2)
   grid::grid.text("NAMPT residual rank (SD)",(p0-5.25)/100,.443,rot=90,gp=grid::gpar(col=ink,fontsize=10.6,fontface=2))
 }
 tx(.9,26,"Adjusted for age, sex, disease group, sequencing depth, nuclear yield and mapped MG0 / MG2 proportions, plus PMI in SEA-AD.",9.95,muted,0)
 ln(.5,24.2,99.5,24.2)
 mark(.5,21.95,"d","Adjusted associations with NAMPT")
 tx(99.2,22,"Post hoc    /    24 comparisons",11,muted,1,2)
 tx(27,18.8,"SEA-AD",11.6,teal,.5,2);tx(68.5,18.8,"MSSM",11.6,blue,.5,2)
 jx<-c(15.3,27,38.7,56.8,68.5,80.2)
 tx(jx,16.4,rep(c("TMM","Detection","Raw CPM"),2),10.6,muted,.5,2)
 tx(93.1,16.4,"Partial r",10.7,muted,.5,2)
 for(i in seq_along(core)){
   y<-13.9-(i-1)*3.05;tx(.8,y,core[i],11.7,if(i==3)teal else ink,0,4)
   zz<-subset(post,gene==core[i]);zz<-zz[order(match(zz$set,c("SEA","MSSM")),match(zz$method,c("TMM","Detection","RawCPM"))),]
   v<-zz$partial_r;boxg(jx,y,11.43,2.88,dive(v,.55))
   tx(jx,y,fmt(v,2),10.9,ifelse(abs(v)>.35,"white",ink),.5,2)
   ix<-zz$q24<.05
   if(any(ix))pt(jx[ix]+4.33,rep(y,sum(ix)),ifelse(abs(v[ix])>.35,"white",ink),.69)
 }
 boxg(90,seq(4.5,14,length.out=65),1.4,.17,dive(seq(-.55,.55,length.out=65),.55))
 tx(92,14,"+0.55",10.2,rust,0);tx(92,9.25,"0",10.2,muted,0);tx(92,4.5,"-0.55",10.2,blue,0)
 tx(.9,1.6,"Dots indicate BH q < 0.05 across all 24 tests. Each column uses the same donor set within a cohort.",10.4,muted,0)
}
figOut(Figs,"Figure_2_Associations",fig2)

    # 10. Portable ZIP writer for DOCX and a complete rerun archive. The R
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
 stopifnot(length(ids)==25,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_KYNU.png","Figure_2_Associations.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_2_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_2_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_2_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 25 tables. Results written to ",out)
 invisible(out)
}
  main()
})
