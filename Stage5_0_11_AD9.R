# AD9  |  R source only  |  A11
# Local input directory: AD9_Stage5_0_11/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Stage5_0_11.zip
# Archive SHA-256: 39a0e4f92974fd8e006cc15584b16dee669412fbbbff045119aeab2f029df449
# Original R SHA-256: 70b5870b305c65ec105f9b4ddc479f98706176d541dacc687994f529771ee3c1
# Input files are external. Retain the complete, unmodified Inputs directory.
# AD9 | Stage 5.0.11 | KYNU across human brain microglia-like and PVM-like populations
# source("E:/AD9/Stage5_0_11_AD9.R",encoding="UTF-8")
# Optional: set AD9_5011_MODE=full, AD9_PYTHON=..., AD9_5011_RAW=... to download and extract the public source matrices with the local optional Python reader. AD9_ROOT overrides the working directory.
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
 proj<-file.path(root,"AD9_Stage5_0_11")
 I<-file.path(proj,"Inputs")
  local_index <- file.path(I, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="32d537c2a73f8f0b90b5431133bbb3c5")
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
# Optional upstream extraction of QCd arrays. This reader does no biological classification.
mode11<-Sys.getenv("AD9_5011_MODE","offline")
if(!mode11%in%c("offline","full"))stop("Choose AD9_5011_MODE=offline or full")
D<-I
if(mode11=="full"){
 raw<-Sys.getenv("AD9_5011_RAW",file.path(proj,"RawCache"))
 py<-Sys.getenv("AD9_PYTHON","python")
 dir.create(raw,recursive=TRUE,showWarnings=FALSE)
 dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 rc<-system2(py,shQuote(c(file.path(I,"extract.py"),raw,cache,file.path(I,"Sources.csv"))))
 if(rc!=0)stop("Raw read failed. Inspect the source version, cache and Python dependencies.")
 equal_gz<-function(n){
   f<-gzfile(file.path(cache,n),"rb");g<-gzfile(file.path(I,n),"rb")
   on.exit({close(f);close(g)})
   repeat{
    x<-readBin(f,"raw",1048576);y<-readBin(g,"raw",1048576)
    if(!identical(x,y))return(FALSE)
    if(!length(x))break
   }
   TRUE
 }
 ids<-paste0(c("VINE","Leng","Olah","SEA"),".csv.gz")
 chk<-data.frame(file=ids,match=vapply(ids,equal_gz,logical(1)))
 put(chk,"Raw_equivalence",audit);stopifnot(all(chk$match));D<-cache
}


# ----- 03  cells -----
# Cells are classified without KYNU, pathology, diagnosis or vascular proximity.
gs<-function(s)strsplit(s," ",fixed=TRUE)[[1]]
mg<-gs("P2RY12 TMEM119 GPR34 SALL1 P2RY13 CX3CR1 OLFML3")
pv<-gs("MRC1 CD163 F13A1 COLEC12 CD163L1 STAB1 MS4A4A")
pan<-gs("C1QA C1QB C1QC CSF1R AIF1 SPI1 TYROBP TREM2 FCER1G LST1 C3AR1")
blood<-gs("S100A8 S100A9 FCN1 VCAN CCR2")
other<-gs("PECAM1 CLDN5 VWF KDR RGS5 PDGFRB ACTA2 MYH11 SLC17A7 GAD1 SNAP25 RBFOX3 AQP4 GFAP PLP1 MOG MOBP")
validate<-gs("LYVE1 FOLR2 SIGLEC8 SLC2A5")
panel<-unique(c(mg,pv,pan,blood,validate,gs("HEXB APOE GPNMB CD74 CD9 SPP1 KYNU HAAO KMO QPRT NAMPT")))
read11<-function(k){
 con<-file.path(D,paste0(k,".csv.gz"))
 f11<-gzfile(con,"rt");names0<-strsplit(readLines(f11,n=1),",",fixed=TRUE)[[1]];close(f11)
 idx<-match("lib",names0);cc<-ifelse(seq_along(names0)>=idx,"integer","character")
 x<-read.csv(con,check.names=FALSE,colClasses=cc,quote="\"",na.strings=c("NA",""))
 stopifnot(all(x$KYNU>=0),all(x$lib>=x$KYNU),all(x$lib>0))
 x
}
# Retain label assignments and reason for non-inclusion. Markers missing from the platform do not count as detected.
prepare<-function(k){
 x<-read11(k)
 region<-if(k=="VINE") ifelse(x$region=="Hpc","Hip","Ctx") else if(k=="Leng") ifelse(grepl("entor",x$region),"EC","SFG") else if(k=="Olah") ifelse(grepl("dorsolateral",x$region),"PFC","TLE") else ifelse(grepl("middle",x$region),"MTG","DLPFC")
 z<-data.frame(cohort=k,r=region,id=x$donor,dx=x$dx,lib=x$lib,nf=x$nf,mt=x$mt,umi=x$KYNU,row=seq_len(nrow(x)),cluster=if(k=="VINE")"none"else x$cluster)
 z$key<-paste(z$cohort,z$r,sep="_")
 for(f in c("age","PMI","sex","Braak","CERAD","ADNC","Thal","assay","ref"))z[[f]]<-if(f%in%names(x))as.character(x[[f]])else NA_character_
 z$barcode11<-if(k=="VINE")paste0(x$sample,"_",x$barcode)else paste0(x$asset,"_",x$rowid)
 stopifnot(!anyDuplicated(z$barcode11))
 pos<-function(u)rowSums(as.matrix(x[u])>0,na.rm=TRUE)
 z$m<-pos(mg);z$p<-pos(pv);z$pan<-pos(pan);z$blood<-pos(blood);z$non<-pos(other)
 z$aM<-pos(gs("P2RY12 TMEM119 GPR34 SALL1 P2RY13"))
 z$aP<-pos(gs("MRC1 F13A1 CD163L1 STAB1"))
 z$qc<-z$nf>=150&z$nf<=6000&z$mt/z$lib<=.10
 z$use<-switch(k,SEA=x$ref=="False"&x$assay=="10x 3' v3",Olah=region=="PFC"&x$cell=="microglial cell",rep(TRUE,nrow(x)))
 z$use[is.na(z$use)]<-FALSE
 shared<-z$qc&z$pan>=1&z$blood<2&z$non<=3
 gate<-function(cond,M,P)ifelse(cond&M,"M",ifelse(cond&P,"P","U"))
 z$marker<-gate(shared,z$m>=2&z$m>z$p&z$aM>=1,z$p>=2&z$p>z$m&z$aP>=1)
 z$strict<-gate(shared&z$pan>=2&z$nf>=200&z$non<=2,z$m>=z$p+2&z$aM>=1,z$p>=z$m+2&z$aP>=1)
 z$noCD<-gate(shared,z$m>=2&z$m>z$p-(x$CD163>0)&z$aM>=1,z$p-(x$CD163>0)>=2&z$p-(x$CD163>0)>z$m&z$aP>=1)
 z$main<-z$marker
 if(k=="SEA"){
  z$main<-gate(rep(TRUE,nrow(z)),z$cluster=="Micro-PVM_2",z$cluster=="Micro-PVM_1")
  z$expanded<-ifelse(z$cluster%in%c("Micro-PVM_2_1-SEAAD","Micro-PVM_2_3-SEAAD","Micro-PVM_3-SEAAD"),"M",z$main)
  z$confirm<-ifelse(z$main==z$marker,z$main,"U")
 }else z$expanded<-z$confirm<-z$main
 a<-z$use
 # Quantitative, non-circular check of marker profiles by group and released cluster.
 mat<-as.matrix(x[a,panel]);s<-z[a,]
 prof<-function(g,typ){
  rows<-rowsum(cbind(n=1,lib=s$lib,mat),g)
  nr<-rows[,1];sz<-rows[,2];v<-rows[,-(1:2),drop=FALSE]
  data.frame(source=typ,group=rownames(rows),n=nr,lib=sz,v/sz*1e6,check.names=FALSE)
 }
 marker<-prof(paste(s$key,s$main,sep="/"),"class")
 cl<-prof(paste(s$key,s$cluster,sep="/"),"cluster")
 hold<-many(split(seq_len(nrow(s)),paste(s$key,s$id,s$main)),function(ii){
  data.frame(key=s$key[ii[1]],id=s$id[ii[1]],class=s$main[ii[1]],n=length(ii),as.data.frame(as.list(colSums(mat[ii,validate,drop=FALSE])/sum(s$lib[ii])*1e6)))
 })
 avail<-data.frame(dataset=k,gene=c("KYNU",mg,pv,validate,pan,blood,other),available=sapply(x[c("KYNU",mg,pv,validate,pan,blood,other)],function(u)!all(is.na(u))))
 fine<-z[z$use & (z$main!="U"|z$strict!="U"|z$noCD!="U"|z$marker!="U"|k=="SEA"),c("key","id","barcode11","cluster","lib","nf","umi","m","p","pan","blood","non","main","marker","strict","noCD")]
 list(meta=z,profiles=rbind(marker,cl),hold=hold,avail=avail,fine=fine)
}
coh<-c("VINE","Leng","Olah","SEA")
items<-lapply(coh,function(k){message("Reading ",k);prepare(k)})
gather<-function(k)join(lapply(items,"[[",k))
meta<-gather("meta")
stopifnot(nrow(meta)==427551)
pn("01_Feature_coverage",gather("avail"))
flow<-many(split(meta,meta$key),function(x){
 a<-x[x$use,];s<-table(factor(a$main,levels=c("M","P","U")))
 data.frame(key=x$key[1],raw=nrow(x),donors_raw=length(unique(x$id)),eligible=nrow(a),donors=length(unique(a$id)),
  M=unname(s[1]),P=unname(s[2]),U=unname(s[3]),K_all=sum(a$umi),K_M=sum(a$umi[a$main=="M"]),K_P=sum(a$umi[a$main=="P"]),K_U=sum(a$umi[a$main=="U"]))
})
pn("02_Flow",flow);print(flow)
pn("03_Class_and_cluster_CPM",gather("profiles"))
pn("04_Held_out_markers",gather("hold"))
pn("05_Cell_assignments",gather("fine"))
dat<-meta[meta$use,];rm(items,meta);invisible(gc())
demog<-unique(dat[c("key","id","dx","age","sex","PMI","CERAD","Braak","ADNC","Thal")])
stopifnot(!anyDuplicated(demog[c("key","id")]))
pn("06_Donor_registry",demog)
summarize11<-function(d,scheme){
 g<-factor(paste(d$key,d$id,sep="/"))
 z<-d[[scheme]]
 S<-function(j)rowsum(cbind(n=1,lib=d$lib,umi=d$umi,det=d$umi>0)*as.numeric(z==j),g)
 m<-S("M");p<-S("P");u<-S("U")
 colnames(m)<-paste0("m",colnames(m));colnames(p)<-paste0("p",colnames(p));colnames(u)<-paste0("u",colnames(u))
 b<-demog[match(rownames(m),paste(demog$key,demog$id,sep="/")),]
 z<-data.frame(b,scheme=scheme,m,p,u,row.names=NULL)
 z$M<-1e6*z$mumi/z$mlib;z$P<-1e6*z$pumi/z$plib;z$delta<-z$P-z$M
 z$cfrac<-100*z$pn/(z$mn+z$pn);z$rfrac<-100*z$plib/(z$mlib+z$plib)
 z$kfrac<-100*z$pumi/(z$mumi+z$pumi)
 z$Mdet<-100*z$mdet/z$mn;z$Pdet<-100*z$pdet/z$pn
 z$mix<-1e6*(z$mumi+z$pumi)/(z$mlib+z$plib)
 z$Mlog<-log2(1e6*(z$mumi+.5)/z$mlib);z$Plog<-log2(1e6*(z$pumi+.5)/z$plib)
 z$ratio<-z$Plog-z$Mlog;z$ok<-pmin(z$mn,z$pn)>=5
 z
}
allpb<-many(c("main","marker","strict","noCD","expanded","confirm"),function(t){
 a<-if(t%in%c("confirm","expanded","marker"))dat[dat$cohort=="SEA",]else dat
 summarize11(a,t)
})
pb<-subset(allpb,scheme=="main")
pn("07_Pseudobulk",pb);pn("08_Alternative_assignments",allpb)
print(with(pb,table(key,ok)))


# ----- 04  infer -----
# Summaries of donor contrasts. The sign test does not assume a symmetric change or use cell-level replicates.
spl<-function(b)split(b,b$key)
keys<-sort(unique(pb$key))
sign11<-function(x){
 x<-x[is.finite(x)];n<-length(x);a<-sum(x>1e-8);b<-sum(x< -1e-8)
 data.frame(n=n,plus=a,minus=b,ties=n-a-b,median=median(x),p=if(a+b>0)binom.test(a,a+b)$p.value else NA_real_)
}
pair11<-function(a,t=5){
 d<-a[pmin(a$mn,a$pn)>=t,]
 av<-function(x)if(length(x))median(x,na.rm=TRUE)else NA_real_
 cbind(data.frame(key=a$key[1],scheme=a$scheme[1],cut=t,n_total=nrow(a),M=av(d$M),P=av(d$P),Mdet=av(d$Mdet),Pdet=av(d$Pdet),
   Pcell=av(d$cfrac),Prna=av(d$rfrac),Pshare=av(d$kfrac),defined=sum(is.finite(d$kfrac)),Mmajor=sum(d$kfrac<50,na.rm=TRUE),
   higherP_and_Mmajor=sum(d$kfrac<50 & d$delta>0,na.rm=TRUE)),sign11(d$delta))
}
pairs<-many(spl(pb),pair11);pairs$q<-p.adjust(pairs$p,"BH")
pn("09_Paired_CPM",pairs);print(pairs)
al<-many(split(allpb,paste(allpb$scheme,allpb$key)),function(a)many(c(1,5,10,20),function(t)pair11(a,t)))
al$q_spec<-ave(al$p,interaction(al$cut,al$scheme,drop=TRUE),FUN=function(v)p.adjust(v,"BH"))
pn("10_Pair_sensitivity",al)
hold<-outRead(4)
checks<-many(keys,function(k){
 a<-subset(hold,key==k&n>=5);m<-subset(a,class=="M");p<-subset(a,class=="P")
 two<-merge(m,p,by="id",suffixes=c("M","P"))
 many(validate,function(g){
  m1<-two[[paste0(g,"M")]];p1<-two[[paste0(g,"P")]]
  cbind(data.frame(key=k,gene=g,M=median(m1),P=median(p1)),sign11(p1-m1))
 })
})
pn("11_Marker_checks",checks)
adonly<-many(spl(pb),function(a){
 ii<-if(startsWith(a$key[1],"SEA"))a$ADNC=="High" else if(startsWith(a$key[1],"VINE"))a$dx=="AD" else if(startsWith(a$key[1],"Leng"))a$Braak=="6" else grepl("^AD",a$id)
 pair11(a[ii,])
})
adonly$q<-p.adjust(adonly$p,"BH");pn("12_High_pathology_or_AD",adonly)
# Exact label permutations for the independent cohorts, holding the observed group counts fixed.
permdesign<-function(x){
 lev<-sort(unique(x));n<-length(x)
 if(length(lev)<2)return(NULL)
 v<-rep(lev[1],n)
 build<-function(x0,free,k){
  if(k==1)return(matrix(x0,nrow=1))
  idx<-combn(free,sum(x==lev[k]),simplify=FALSE)
  do.call(rbind,lapply(idx,function(j){h<-x0;h[j]<-lev[k];build(h,setdiff(free,j),k-1)}))
 }
 build(v,seq_along(x),length(lev))
}
perms<-function(x,Y,k){
 x<-as.numeric(x);Y<-as.matrix(Y);n<-length(x);stopifnot(all(is.finite(Y)),all(is.finite(x)))
 out<-data.frame(key=k,endpoint=colnames(Y),n=n,levels=paste(names(table(x)),table(x),sep="=",collapse=" | "),beta=NA_real_,p=NA_real_,permutations=0)
 if(n<5||length(unique(x))<2)return(out)
 A<-permdesign(x)-mean(x)
 coef<-drop(crossprod(x-mean(x),Y))/sum((x-mean(x))^2)
 test<-A%*%Y/sum((x-mean(x))^2)
 out$beta<-coef;out$p<-colMeans(abs(test)>=matrix(abs(coef)-1e-9,nrow(test),ncol(Y),byrow=TRUE));out$permutations<-nrow(test);out
}
external<-subset(pb,ok&grepl("VINE|Leng",key))
endp<-c("cfrac","M","P","delta","mix")
ext<-many(spl(external),function(d){
 x<-if(startsWith(d$key[1],"VINE"))d$dx=="AD" else as.numeric(d$Braak)
 perms(x,d[endp],d$key[1])
})
ext$q<-p.adjust(ext$p,"BH");pn("13_Independent_gradients",ext)
# Broad, published microglial annotations. They do not imply pure microglia.
donorsets<-function(x){
 many(split(x,paste(x$key,x$id)),function(t){
  data.frame(key=t$key[1],id=t$id[1],Braak=t$Braak[1],CERAD=t$CERAD[1],n=nrow(t),lib=sum(t$lib),umi=sum(t$umi),CPM=1e6*sum(t$umi)/sum(t$lib),detection=mean(t$umi>0)*100)
 })
}
broad<-donorsets(dat[dat$cohort!="VINE",])
pn("14_Broad_donors",broad)
broadL<-many(spl(subset(broad,grepl("Leng",key))),function(d)perms(d$Braak,d[c("CPM","detection")],d$key[1]))
broadL$q<-p.adjust(broadL$p,"BH");pn("15_Leng_broad_Braak",broadL)
# Score stages from the level labels. An ordinal unit is a one-step change, not elapsed time.
prep11<-function(d){
 d$cerad<-match(d$CERAD,c("Absent","Sparse","Moderate","Frequent"))-1
 d$adnc<-match(d$ADNC,c("Not AD","Low","Intermediate","High"))-1
 d$braak<-match(sub("Braak ","",d$Braak),c("0","I","II","III","IV","V","VI"))-1
 d$thal<-as.numeric(sub("Thal ","",d$Thal))
 stopifnot(!anyNA(d[c("cerad","adnc","braak","thal","age","sex","PMI")]))
 d$logDepth<-log2((d$mlib+d$plib)/(d$mn+d$pn))
 d
}
sea<-prep11(subset(allpb,grepl("SEA",key)))
# HC3 covariance with residual t reference. Exact delete-one coefficient range for each contrast.
hc<-function(d,Y,axis="cerad",adj="basic"){
 y<-as.matrix(Y);score<-d[[axis]]
 X<-switch(adj,basic=model.matrix(~score+age+sex+PMI,d),raw=cbind(1,score),
   depth=model.matrix(~score+age+sex+PMI+logDepth,d),
   tau=model.matrix(~score+braak+age+sex+PMI,d),
   factor=model.matrix(~factor(score)+age+sex+PMI,d))
 j<-if(adj=="factor")which(colnames(X)=="factor(score)3")else 2
 stopifnot(nrow(X)==nrow(y),all(is.finite(y)),qr(X)$rank==ncol(X))
 W<-solve(crossprod(X),t(X));b<-W%*%y;e<-y-X%*%b;h<-colSums(t(X)*W);df<-nrow(X)-ncol(X)
 stopifnot(max(h)<.9999999)
 inf<-e*(W[j,]/(1-h));se<-sqrt(colSums(inf^2));est<-b[j,];crit<-qt(.975,df)
 loo<-matrix(est,nrow(X),ncol(y),byrow=TRUE)-inf
 data.frame(key=d$key[1],axis=axis,adj=adj,endpoint=colnames(y),n=nrow(y),beta=est,se=se,lo=est-crit*se,hi=est+crit*se,p=2*stats::pt(-abs(est/se),df),
  loo_min=apply(loo,2,min),loo_max=apply(loo,2,max),max_h=max(h),row.names=NULL)
}
prim<-subset(sea,scheme=="main"&ok)
seaEff<-many(spl(prim),function(d)hc(d,d[endp]))
seaEff$q<-p.adjust(seaEff$p,"BH")
pn("16_SEA_CERAD",seaEff);print(seaEff[,c("key","endpoint","beta","lo","hi","p","q")])
oth<-many(c("braak","thal","adnc"),function(axis)many(spl(prim),function(d)hc(d,d[endp],axis)))
oth$q<-p.adjust(oth$p,"BH");pn("17_SEA_pathology",oth)
sens<-many(c("main","expanded","marker","strict","confirm","noCD","cut10","cut1","raw","tau","depth","factor"),function(sp){
 a<-if(sp%in%unique(sea$scheme))sp else "main"
 t<-if(sp=="cut1")1 else if(sp=="cut10")10 else 5
 adj<-if(sp%in%c("raw","tau","depth","factor"))sp else "basic"
 b<-subset(sea,scheme==a&mn>=t&pn>=t)
 many(spl(b),function(d){
  out<-tryCatch(hc(d,d[c(endp,"Mlog","Plog","ratio","Mdet","Pdet")],adj=adj),error=function(e){
    if(sp=="cut10"&&d$key[1]=="SEA_DLPFC"){message("Sparse covariate stratum in DLPFC cut10. Unadjusted sensitivity.");hc(d,d[c(endp,"Mlog","Plog","ratio","Mdet","Pdet")],adj="raw")}else stop(e)
  })
  cbind(spec=sp,out)
 })
})
sens$q_spec<-ave(sens$p,sens$spec,FUN=function(v)p.adjust(v,"BH"))
pn("18_SEA_sensitivity",sens)
bygr<-many(split(prim,paste(prim$key,prim$cerad)),function(d){
 a<-d[1,c("key","cerad","CERAD")]
 cbind(a,n=nrow(d),as.data.frame(as.list(colMeans(d[c(endp,"Mdet","Pdet","rfrac","kfrac")],na.rm=TRUE))))
})
pn("19_SEA_group_means",bygr)
# Retain all donors for the composition endpoint and each cell class separately when possible.
indiv<-many(spl(subset(sea,scheme=="main")),function(u){
 many(c("cfrac","M","P","all"),function(k){
  d<-switch(k,M=u[u$mn>=5,],P=u[u$pn>=5,],u)
  d$all<-1e6*(d$mumi+d$pumi+d$uumi)/(d$mlib+d$plib+d$ulib)
  hc(d,d[k])
 })
})
indiv$q<-p.adjust(indiv$p,"BH");pn("20_SEA_eligible_per_endpoint",indiv)


# ----- 05  parts -----
# Exact four-factor decomposition (descriptive, no mediation inference).
# f is recovered P fraction, r is the ratio of sequencing depth per P versus M nucleus.
# mix = ((1-f)*M + f*r*P)/(1-f+f*r). Average marginal contrasts over every factor ordering.
# Fixed reference = region-specific medians of f,r,M,P. Components and mixed signal have identical design matrices.
parts<-function(t){
 A<-data.frame(f=t$cfrac/100,r=(t$plib/t$pn)/(t$mlib/t$mn),M=t$M,P=t$P)
 ref<-vapply(A,median,numeric(1));cols<-c("composition","depth","within_M","within_P")
 H<-sapply(0:15,function(b){
   v<-A
   for(j in 1:4)if(!bitwAnd(b,2^(j-1)))v[[j]]<-ref[j]
   with(v,((1-f)*M+f*r*P)/(1-f+f*r))
 })
 V<-matrix(0,nrow(A),4,dimnames=list(NULL,cols))
 for(j in 1:4)for(b in 0:15)if(!bitwAnd(b,2^(j-1))){
   k<-sum(as.integer(intToBits(b))[1:4]);V[,j]<-V[,j]+(H[,b+1+2^(j-1)]-H[,b+1])/(4*choose(3,k))
 }
 eq<-ref[1]*ref[2]/(1-ref[1]+ref[1]*ref[2])
 stopifnot(max(abs(rowSums(V)+H[,1]-t$mix))<1e-8)
 data.frame(key=t$key,id=t$id,f=A$f,r=A$r,ref_f=ref[1],ref_r=ref[2],ref_M=ref[3],ref_P=ref[4],baseline=H[,1],mix=t$mix,V,standardized=(1-eq)*A$M+eq*A$P,row.names=NULL)
}
pparts<-many(spl(subset(pb,ok)),parts)
pn("21_Decomposition_donor",pparts)
cols<-c("mix","composition","depth","within_M","within_P","standardized")
dcalc<-function(d){
 vv<-parts(d)[cols];k<-d$key[1]
 if(startsWith(k,"SEA"))ans<-hc(d,vv)else{
  x<-if(startsWith(k,"VINE"))as.numeric(d$dx=="AD")else as.numeric(d$Braak)
  s<-perms(x,vv,k)
  ans<-data.frame(key=k,axis=if(startsWith(k,"VINE"))"AD_vs_control"else"braak",adj="raw",endpoint=s$endpoint,n=s$n,beta=s$beta,se=NA_real_,lo=NA_real_,hi=NA_real_,p=s$p,loo_min=NA_real_,loo_max=NA_real_,max_h=NA_real_)
 }
 stopifnot(abs(ans$beta[1]-sum(ans$beta[2:5]))<1e-7)
 ans
}
dc<-rbind(many(spl(external),dcalc),many(spl(prim),dcalc))
dc$q_exploratory<-p.adjust(dc$p,"BH")
pn("22_Decomposition_slopes",dc)
print(dc[grepl("SEA",dc$key),c("key","endpoint","beta","lo","hi")])
# Cell-level analytic rarefaction, fixed m=500 captured molecules.
# An observation below the threshold is omitted, never imputed.
dep<-subset(dat,main!="U"&lib>=500)
dep$detect500<-ifelse(dep$umi==0,0,1-phyper(0,dep$umi,dep$lib-dep$umi,500))
ag<-many(split(dep,paste(dep$key,dep$id,dep$main)),function(t){
 data.frame(key=t$key[1],id=t$id[1],cell=t$main[1],n=nrow(t),raw=mean(t$umi>0)*100,std=mean(t$detect500)*100)
})
both<-merge(subset(ag,cell=="M"),subset(ag,cell=="P"),by=c("key","id"),suffixes=c("_M","_P"))
both<-subset(both,n_M>=5&n_P>=5)
pn("23_Rarefied_donor",both)
s500<-many(spl(both),function(d)cbind(key=d$key[1],M=median(d$std_M),P=median(d$std_P),sign11(d$std_P-d$std_M)))
s500$q<-p.adjust(s500$p,"BH")
pn("24_Rarefied_summary",s500)
# Conservative specificity check retaining the other myeloid supertypes in the denominator.
sx<-subset(dat,cohort=="SEA")
cs<-many(split(sx,paste(sx$key,sx$id,sx$cluster)),function(t){
 data.frame(key=t$key[1],id=t$id[1],cluster=t$cluster[1],n=nrow(t),lib=sum(t$lib),umi=sum(t$umi),cpm=sum(t$umi)/sum(t$lib)*1e6)
})
cs$share<-100*cs$umi/ave(cs$umi,cs$key,cs$id,FUN=sum)
pn("25_SEA_state_donor",cs)
cc<-many(split(cs,paste(cs$key,cs$cluster)),function(t)data.frame(key=t$key[1],cluster=t$cluster[1],donors=nrow(t),n=sum(t$n),umi=sum(t$umi),cpm=1e6*sum(t$umi)/sum(t$lib),eligible=sum(t$n>=5),medianCPM=median(t$cpm[t$n>=5]),median_share_when_present=median(t$share,na.rm=TRUE)))
pn("26_SEA_state_summary",cc)
# Track the proportion of total KYNU counts assigned to each core class or to other supertypes.
fr<-many(spl(prim),function(t){
 tot<-t$mumi+t$pumi+t$uumi
 data.frame(key=t$key,id=t$id,M=100*t$mumi/tot,P=100*t$pumi/tot,other=100*t$uumi/tot,shareP_pair=t$kfrac)
})
pn("27_SEA_all_shares",fr)
# Paired regions do not add independent donors. Agreement of within-donor differences.
twoRegions<-function(cohort,reg1,reg2){
 x<-subset(pb,key==paste0(cohort,"_",reg1)&ok)
 y<-subset(pb,key==paste0(cohort,"_",reg2)&ok)
 z<-merge(x,y,by="id");data.frame(cohort=cohort,id=z$id,first=reg1,second=reg2,d1=z$delta.x,d2=z$delta.y,bothP=z$delta.x>0&z$delta.y>0)
}
bothreg<-rbind(twoRegions("SEA","MTG","DLPFC"),twoRegions("Leng","EC","SFG"))
pn("28_Regional_agreement",bothreg)
# Gate stability and eligibility by pathological grade
qc11<-many(split(sea[sea$scheme=="main",],paste(subset(sea,scheme=="main")$key,subset(sea,scheme=="main")$cerad)),function(d){
 data.frame(key=d$key[1],grade=d$CERAD[1],all=nrow(d),eligible=sum(d$ok),pct=100*mean(d$ok),median_m=median(d$mn),median_p=median(d$pn))
})
pn("29_Eligibility_by_grade",qc11)
# Compare the independent signature rule against the SEA-AD core and unclassified supertypes.
ov<-many(split(sx,sx$key),function(t){
 a<-as.data.frame(table(supertype=t$cluster,signature=t$marker))
 data.frame(key=t$key[1],a)
})
pn("30_SEA_gate_crosscheck",ov)


# ----- 06  extra -----
# Audit dependence of the rarefaction result on depth and the set of donors retained.
rareaudit<-many(c(250,500,1000),function(N){
 d<-dat[dat$main!="U"&dat$lib>=N,]
 d$prob<-phyper(0,d$umi,d$lib-d$umi,N,lower.tail=FALSE)*100
 v<-aggregate(cbind(n=rep(1,nrow(d)),prob=d$prob,umi=d$umi,lib=d$lib),d[c("key","id","main")],sum)
 u<-merge(subset(v,main=="M"),subset(v,main=="P"),by=c("key","id"))
 u<-subset(u,n.x>=5&n.y>=5)
 u$std<-u$prob.y/u$n.y-u$prob.x/u$n.x
 u$cpm<-(u$umi.y/u$lib.y-u$umi.x/u$lib.x)*1e6
 many(keys,function(k){
  a<-subset(u,key==k);b<-subset(pb,key==k&id%in%a$id)
  cbind(key=k,depth=N,sign11(a$std),paired_cpm_median=median(a$cpm),paired_cpm_plus=sum(a$cpm>0),all_depth_cpm_plus=sum(b$delta>0))
 })
})
rareaudit$q_all<-p.adjust(rareaudit$p,"BH",n=21)
pn("31_Rarefaction_depth_audit",rareaudit)
# Same donor sensitivity and a descriptive median of differences after dropping each donor.
jack<-many(spl(subset(pb,ok)),function(d){
 many(seq_len(nrow(d)),function(j){
  s<-sign11(d$delta[-j])
  cbind(key=d$key[1],dropped=d$id[j],s)
 })
})
pn("32_Leave_one_out",jack)
# Include the full original labels in a state-level sensitivity check. Do not relabel the VCAN-high population as PVM.
statetests<-many(split(cs,paste(cs$key,cs$cluster)),function(a){
 b<-merge(prim[prim$key==a$key[1],],a,by=c("key","id"))
 b<-b[b$n>=5,];if(nrow(b)<30)return(NULL)
 z<-tryCatch(hc(b,b["cpm"]),error=function(e)NULL)
 if(is.null(z))return(NULL)
 cbind(cluster=a$cluster[1],z)
})
statetests$q<-p.adjust(statetests$p,"BH");pn("33_Within_state_CERAD",statetests)
# A single donor-level diagnostic instead of treating the two regions as independent samples.
pairreg<-many(split(bothreg,bothreg$cohort),function(d)cbind(cohort=d$cohort[1],bothP=sum(d$bothP),sign11((d$d1+d$d2)/2)))
pairreg$q<-p.adjust(pairreg$p,"BH");pn("34_Cross_region_average",pairreg)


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
kk<-c("VINE_Hip","VINE_Ctx","Leng_EC","Leng_SFG","Olah_PFC","SEA_MTG","SEA_DLPFC")
labs11<-c("VINE   Hip","VINE   Ctx","Leng   EC","Leng   SFG","Olah   PFC","SEA   MTG","SEA   DLPFC")
swarm<-function(x,gap=.73){
 d<-numeric(length(x));ix<-order(x)
 for(j in seq_along(ix)){
  i<-ix[j];p<-ix[seq_len(j-1L)];p<-p[abs(x[p]-x[i])<gap]
  if(length(p)){ss<-c(0,as.numeric(rbind(1:40,-(1:40))))
   d[i]<-ss[!ss%in%d[p]][1]}
 }
 d*min(.71,2.2/(max(abs(d))+.1))
}
fig1<-function(){
 s<-outRead(9);s<-s[match(kk,s$key),];d<-subset(outRead(7),ok)
 mark(1,97.5,"a","Within-donor KYNU expression across human brain datasets")
 key10(1,93.8,"Higher in microglia-like cells",teal);key10(29,93.8,"Higher in PVM-like cells",rust)
 pt(55,93.8,ink,1.3,18);tx(56.5,93.8,"Median",10.6,muted,0)
 tx(99,93.8,"Each dot is a donor",11,muted,1)
 tx(1,89.7,"Dataset",10.6,muted,0,2);tx(17.5,89.7,"P > M",10.6,muted,.5,2)
 tx(48,89.7,"PVM-like minus microglia-like (CPM)",10.8,ink,.5,2)
 tx(80,89.7,"Median",10.6,muted,.5,2);tx(94,89.7,"BH q",10.6,muted,.5,2)
 X<-function(x)xx(23,74,asinh(-240/100),asinh(750/100))(asinh(x/100))
 for(j in c(-200,-100,0,100,200,400,700)){
  ln(X(j),87.7,X(j),46.2,if(j==0)muted else faint,1,if(j==0)2 else 1)
  tx(X(j),44.5,j,10.3,muted)
 }
 Y<-c(84.8,79.5,73.5,68.2,62.3,55.9,49.5)
 for(i in seq_along(kk)){
  z<-d[d$key==kk[i],];r<-s[i,];y<-Y[i];x<-X(z$delta)
  tx(1,y,labs11[i],11,if(i>=6)blue else ink,0,2)
  tx(17.5,y,sprintf("%d/%d",r$plus,r$n),10.6,ink)
  pt(x,y+swarm(x),ifelse(z$delta>0,alpha1(rust,.82),ifelse(z$delta<0,alpha1(teal,.8),pale)),if(i>=6).83 else .98)
  pt(X(r$median),y-if(i<6)1.15 else 2.05,"white",1.85,18);pt(X(r$median),y-if(i<6)1.15 else 2.05,ink,1.37,18)
  tx(80,y,if(r$median==0)"0.0"else fmt(r$median,1),11,ink,.5,2)
  tx(94,y,if(r$q<.001)sprintf("%.2e",r$q)else sprintf("%.3f",r$q),10.65,if(r$q<.05)teal else muted,.5,if(r$q<.05)2 else 1)
 }
 for(j in c(76.5,65.25,59.3))ln(1,j,99,j,faint2,.8)
 lineH(41.8);ln(50.3,1.8,50.3,40.2,faint2)
 mark(1,39.1,"b","PVM-like share of the two classes")
 key10(1,35.4,"Cells",blue);key10(11,35.4,"RNA counts",purple);key10(26,35.4,"KYNU counts",rust)
 F<-xx(14.8,42.6,0,100)
 for(j in c(0,25,50,75,100)){ln(F(j),32.8,F(j),6.8,if(j==50)muted else faint,.9,if(j==50)2 else 1);tx(F(j),5,j,10,muted)}
 g<-outRead(3);cols<-c("P2RY12","SALL1","TMEM119","MRC1","F13A1","LYVE1","KYNU")
 mark(52,39.1,"c","Expression contrast by marker")
 tx(52,35.5,"Pooled log2 ratio (P / M)   /   1 CPM offset",10.5,muted,0)
 x0<-seq(67.3,96,length.out=7)
 for(l in 1:7)tx(x0[l],32.3,c("P2RY12","SALL1","TMEM","MRC1","F13A1","LYVE1","KYNU")[l],8.95,if(l==7)rust else muted,.5,2)
 for(i in 1:7){
  r<-s[i,];y<-32.8-3.63*i
  tx(1,y,labs11[i],10.2,ink,0)
  v<-c(r$Pcell,r$Prna,r$Pshare)
  ln(F(min(v)),y,F(max(v)),y,muted,1.4)
  for(l in 1:3)pt(F(v[l]),y+c(.68,0,-.68)[l],c(blue,purple,rust)[l],.76,c(16,15,18)[l])
  tx(49.2,y,sprintf("%.1f",v[3]),10,rust,1,2)
  tx(52,y,labs11[i],10.2,ink,0)
  a<-g[g$source=="class"&g$group==paste0(kk[i],"/M"),cols]
  b<-g[g$source=="class"&g$group==paste0(kk[i],"/P"),cols]
  rr<-log2((as.numeric(b)+1)/(as.numeric(a)+1))
  for(l in 1:7){
   z<-rr[l];boxg(x0[l],y,4.58,3.39,dive(-z,4))
   tx(x0[l],y,sprintf("%.1f",z),9.8,if(abs(z)>2.5)white11 else ink,.5,2)
  }
 }
 tx(1,1.9,"Median shares (%)    /    numbers show KYNU",10.4,muted,0)
 tx(52,4.2,"TMEM = TMEM119     /     colour range \u00b14",10,muted,0)
 tx(52,1.7,"Teal   M-enriched",10.4,teal,0,2);tx(78,1.7,"Rust   P-enriched",10.4,rust,0,2)
}
white11<-"#FFFFFF"
figOut(Figs,"Figure_1_Lineage",fig1)


# ----- 09  f2 -----
fig2<-function(){
 mark(1,97.6,"a","Same donors in two regions")
 tx(1,94.2,"PVM-like minus microglia-like KYNU (CPM)",10.5,muted,0)
 z<-subset(outRead(28),cohort=="SEA")
 X<-function(s)xx(7.4,41.4,asinh(-180/100),asinh(720/100))(asinh(s/100))
 Y<-function(s)xx(67.4,90.9,asinh(-180/100),asinh(720/100))(asinh(s/100))
 boxg((X(0)+41.4)/2,(Y(0)+90.9)/2,41.4-X(0),90.9-Y(0),"#FBF1ED")
 for(u in c(-150,0,100,300,700)){
  ln(X(u),67.4,X(u),90.9,if(u==0)muted else faint,1,if(u==0)2 else 1)
  ln(7.4,Y(u),41.4,Y(u),if(u==0)muted else faint,1,if(u==0)2 else 1)
  tx(X(u),65.5,u,9.5,muted);tx(6.5,Y(u),u,9.5,muted,1)
 }
 tx(7.4,92.2,"DLPFC",10.4,ink,0,2);tx(40,62.8,"MTG",10.4,ink,1,2)
 tx(1,62.8,paste(sum(z$bothP),"of",nrow(z),"positive in both regions"),10.75,rust,0,2)
 pt(X(z$d1),Y(z$d2),ifelse(z$bothP,alpha1(rust,.81),ifelse(z$d1<0&z$d2<0,teal,alpha1(blue,.8))),.95)
 ln(44.4,62,44.4,98.4,faint2)
 mark(46.5,97.6,"b","Sensitivity to cell classification")
 key10(46.5,94,"MTG",teal);key10(54.5,94,"DLPFC",blue)
 tx(99,94,"Median paired difference (CPM)",10.5,muted,1)
 D<-subset(outRead(10),cut==5&grepl("SEA",key))
 schemes<-c("main","expanded","confirm","marker","strict","noCD")
 f<-xx(65,91,0,100)
 for(j in c(0,25,50,75,100)){ln(f(j),65.2,f(j),91.7);tx(f(j),63.4,j,10,muted)}
 for(i in 1:6){
  g<-D[D$scheme==schemes[i],];g<-g[order(g$key,decreasing=TRUE),]
  y<-93.8-i*4.36;v<-g$median
  tx(46.5,y,c("Core labels","Expanded M","Concordant","Markers","Strict markers","No CD163")[i],10.75,ink,0,if(i==1)2 else 1)
  ln(f(0),y-.78,f(v[2]),y-.78,alpha1(blue,.45),2.5);ln(f(0),y+.78,f(v[1]),y+.78,alpha1(teal,.5),2.5)
  pt(f(v),y+c(.78,-.78),c(teal,blue),.9)
  tx(99,y+.91,sprintf("%.1f",v[1]),10.2,teal,1,2);tx(99,y-.91,sprintf("%.1f",v[2]),10.2,blue,1,2)
 }
 lineH(60.1)
 mark(1,57.4,"c","KYNU expression across CERAD plaque categories")
 key10(67,57.4,"Microglia-like",teal);key10(84,57.4,"PVM-like",rust)
 B<-subset(outRead(7),ok);S<-outRead(16)
 for(j in 1:2){
  l<-1+(j-1)*50.6;k<-c("SEA_MTG","SEA_DLPFC")[j]
  d<-B[B$key==k,];Y<-function(u)xx(36.6,52.3,0,sqrt(1120))(sqrt(u))
  tx(l,54.5,sprintf("%s    /    %d donors",sub("SEA_","",k),nrow(d)),11,ink,0,2)
  tx(l+46.7,54.5,"CPM",10.6,muted,1)
  for(t in c(0,100,400,900)){
   ln(l+5.5,Y(t),l+47.8,Y(t));tx(l+4.5,Y(t),t,9.6,muted,1)
  }
  for(i in 1:4){
   u<-d[d$CERAD==c("Absent","Sparse","Moderate","Frequent")[i],]
   x<-l+11+(i-1)*10.3
   tx(x,34.5,c("Absent","Sparse","Moderate","Frequent")[i],10,muted)
   tx(x,32.55,paste0("n = ",nrow(u)),9.6,muted)
   for(h in 1:2){
    col<-c(teal,rust)[h];z<-sort(u[[c("M","P")[h]]]);x1<-x+c(-1.9,1.9)[h]
    pt(x1+.77*swarm(Y(z),.68),Y(z),alpha1(col,.48),.69)
    ln(x1-1.32,Y(median(z)),x1+1.32,Y(median(z)),col,2.6)
   }
  }
 }
 lineH(30.4);mark(1,27.6,"d","Components of the CERAD slope")
 tx(99,27.6,"Adjusted CPM per grade   /   bars show cumulative change",10.35,muted,1)
 G<-outRead(22)
 for(j in 1:2){
  l<-1+(j-1)*50.6;k<-c("SEA_MTG","SEA_DLPFC")[j];d<-G[G$key==k,]
  v<-d$beta[2:5];a<-c(0,cumsum(v));Y<-xx(6.6,21.3,-5,4)
  tx(l,23.6,sub("SEA_","",k),11,ink,0,2)
  tx(l+47.7,23.6,paste0("Fixed weights   ",fmt(d$beta[6],2)),10.4,muted,1)
  for(t in c(-4,-2,0,2,4)){
   ln(l+3.5,Y(t),l+48,Y(t),if(t==0)muted else faint)
   tx(l+2.6,Y(t),t,9,muted,1)
  }
  for(i in 1:5){
   x<-l+8+(i-1)*9.05
   co<-c(blue,purple,teal,rust,ink)[i]
   low<-if(i==5)0 else a[i];high<-if(i==5)a[5]else a[i+1]
   if(i<5)ln(x+3.15,Y(high),x+5.9,Y(high),muted,1.2,2)
   boxg(x,mean(Y(c(low,high))),6.3,abs(Y(high)-Y(low)),co)
   ln(x-3.15,Y(high),x+3.15,Y(high),co,.85)
   tx(x,4.5,c("Cell mix","Depth","Within M","Within P","Net")[i],9.9,muted)
   tx(x,2.1,fmt(high-low,2),11,co,.5,2)
  }
 }
 ln(50,32.6,50,55.1,faint2);ln(50,1.5,50,24.5,faint2)
}
figOut(Figs,"Figure_2_Pathology",fig2)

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
 stopifnot(length(ids)==34,all(grepl("^[A-Za-z0-9_]+[.]csv$",ids)))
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
 stopifnot(all(file.copy(file.path(Figs,c("Figure_1_Lineage.png","Figure_2_Pathology.png")),
                     file.path(medias,c("image1.png","image2.png")))))
 mem<-list.files(tmpd,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
 zip_files(file.path(out,"Report","AD9_Stage5_0_11_Report_CN.docx"),file.path(tmpd,mem),mem)
 sf<-file.path(root,"Stage5_0_11_AD9.R")
 mem<-list.files(out,recursive=TRUE)
 zip_files(file.path(out,"AD9_Stage5_0_11_Rebuild.zip"),
          c(file.path(out,mem),if(file.exists(sf))sf),c(mem,if(file.exists(sf))basename(sf)))
 message("Verified all 34 tables. Results written to ",out)
 invisible(out)
}
  main()
})
