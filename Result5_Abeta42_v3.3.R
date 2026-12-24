# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9 | Result 5 v3.3 | GSE205803 | Published microglial Aβ42 sort fractions
# source("E:/AD9/Result5_Abeta42_v3.3.R",encoding="UTF-8")
# R >= 4.2, base/recommended packages only. Offline with the supplied Inputs folder.
# No count model, no pairing by sample number. See README for the verified-design option.
local({
 run5 <- function(){
    old <- options(stringsAsFactors=FALSE,OutDec=".",digits=12,timeout=max(180,getOption("timeout",60)))
    on.exit(options(old),add=TRUE)
    ck <- function(ok,...)if(!isTRUE(ok))stop(...,call.=FALSE)
    ck(getRversion()>="4.2" && all(capabilities(c("cairo","png","tiff"))),"R >=4.2 with Cairo, PNG and TIFF is required.")
    root<-normalizePath(Sys.getenv("AD9_ROOT","E:/AD9/"),winslash="/",mustWork=TRUE)
    src<-Sys.getenv("AD9_R5_INPUT",file.path(root,"Result5_v3.3","Inputs"))
    if(!dir.exists(src)&&!nzchar(Sys.getenv("AD9_R5_INPUT"))&&dir.exists(file.path(root,"Result5_v3.2","Inputs")))src<-file.path(root,"Result5_v3.2","Inputs")
    if(!dir.exists(src)&&!nzchar(Sys.getenv("AD9_R5_INPUT"))&&dir.exists(file.path(root,"Result5_v3.1","Inputs")))src<-file.path(root,"Result5_v3.1","Inputs")
    parent<-file.path(root,"18_Result5_Abeta42_v3.3")
    out<-file.path(parent,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
    ck(!dir.exists(out)&&dir.create(out,recursive=TRUE),"Output unavailable: ",out)
    share<-file.path(out,"Share"); td<-file.path(share,"Tables");fd<-file.path(share,"Figures")
    dir.create(td,recursive=TRUE);dir.create(file.path(fd,"Panels"),recursive=TRUE)
    logp<-file.path(out,"Run_log.txt")
    note<-function(...){m<-paste0(format(Sys.time(),"%H:%M:%S")," | ",paste0(...,collapse=""));cat(m,"\n");cat(m,"\n",file=logp,append=TRUE)}
    tab<-function(x,name)write.csv(x,file.path(td,paste0(name,".csv")),row.names=FALSE,na="NA",fileEncoding="UTF-8")
    put<-function(x,name)writeLines(enc2utf8(x),file.path(share,paste0(name,".txt")),useBytes=TRUE)
    writeLines("INCOMPLETE",file.path(out,"STATUS.txt"))
    note("Output: ",out)
    files<-c("GSE205803_family.soft.gz","GSE205803_series_matrix.txt.gz","GSE205803_matrix_raw.tpm.txt.gz")
    ids<-c("75e6783cb6d065dccb5395e913afce67","473a819ee532334f2e57218d0ea1d252","0411abe5d95b0590659e602dd2c06692")
    urls<-paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205803/",c("soft/","matrix/","suppl/"),files)
    if(!dir.exists(src)&&!nzchar(Sys.getenv("AD9_R5_INPUT"))) {
      src<-file.path(parent,"GEO_cache")
      dir.create(src,showWarnings=FALSE)
      for(j in seq_along(files)){
        dst<-file.path(src,files[j]);if(file.exists(dst))next
        note("Fetching ",files[j]," from NCBI")
        tmp<-tempfile(tmpdir=src)
        ck(utils::download.file(urls[j],tmp,mode="wb",quiet=TRUE)==0&&unname(tools::md5sum(tmp))==ids[j],"Incomplete or revised GEO file. Use the archived Inputs.")
        ck(file.rename(tmp,dst),"Cannot cache ",files[j])
      }
    }
    note("Inputs: ",src)
    fn<-function(n)file.path(src,n)
    ck(all(file.exists(fn(files)))&&all(unname(tools::md5sum(fn(files)))==ids),"Missing or changed GEO files. Restore Result5_v3.3/Inputs from the full package.")
    manifest<-data.frame(file=files,md5=ids,source=urls)
    if(file.exists(fn("Sources.csv"))){
      manifest<-read.csv(fn("Sources.csv"))
      ck(all(file.exists(fn(manifest$file)))&&all(unname(tools::md5sum(fn(manifest$file)))==manifest$md5),"Evidence snapshot differs from manifest.")
    }
    tab(manifest,"00_Inputs")
    # Audited lookup snapshots. The full archive includes the underlying records.
    index <- read.csv(text='GSM,biosample,SRX,runs,spots,age,treatment_attribute,n_attributes
GSM6229621,SAMN28950363,SRX15659638,4,30609152,Young,1,12
GSM6229622,SAMN28950362,SRX15659639,4,23825330,Young,1,12
GSM6229623,SAMN28950361,SRX15659640,4,24531661,Young,1,12
GSM6229624,SAMN28950360,SRX15659641,4,25660053,Young,1,12
GSM6229625,SAMN28950359,SRX15659642,4,31865421,Young,0,11
GSM6229626,SAMN28950358,SRX15659643,4,25441221,Young,0,11
GSM6229627,SAMN28950357,SRX15659644,4,24638537,Young,0,11
GSM6229628,SAMN28950356,SRX15659645,4,26817021,Young,0,11
GSM6229629,SAMN28950355,SRX15659646,4,34126855,Old,1,12
GSM6229630,SAMN28950354,SRX15659647,4,23795093,Old,1,12
GSM6229631,SAMN28950353,SRX15659648,4,26942177,Old,1,12
GSM6229632,SAMN28950352,SRX15659649,4,26606416,Old,1,12
GSM6229633,SAMN28950351,SRX15659650,4,31359757,Old,0,11
GSM6229634,SAMN28950350,SRX15659651,4,22907397,Old,0,11
GSM6229635,SAMN28950349,SRX15659652,4,24205673,Old,0,11
GSM6229636,SAMN28950348,SRX15659653,4,26268143,Old,0,11',stringsAsFactors=FALSE)
    ortho <- read.csv(text='human,mouse,branch,human_Ensembl,mouse_Ensembl,HGNC,MGI,type
KYNU,Kynu,M3,ENSG00000115919,ENSMUSG00000026866,HGNC:6469,MGI:1918039,ortholog_one2one
HAAO,Haao,M3,ENSG00000162882,ENSMUSG00000000673,HGNC:4796,MGI:1349444,ortholog_one2one
QPRT,Qprt,M4,ENSG00000103485,ENSMUSG00000030674,HGNC:9755,MGI:1914625,ortholog_one2one
NAMPT,Nampt,M1,ENSG00000105835,ENSMUSG00000020572,HGNC:30092,MGI:1929865,ortholog_one2one',stringsAsFactors=FALSE)
    genes<-ortho$mouse
    readgz<-function(n){con<-gzfile(n,"rt");on.exit(close(con));readLines(con,warn=FALSE)}
    soft<-readgz(fn(files[1]));matmeta<-readgz(fn(files[2]))
    starts<-grep("^\\^SAMPLE = ",soft)
    one<-function(x){ck(length(x)==1L,"Non-unique metadata value");x}
    parse1<-function(i){
      l<-soft[starts[i]:(c(starts,length(soft)+1)[i+1]-1)]
      field<-function(key){p<-paste0("!Sample_",key," = ");substring(l[startsWith(l,p)],nchar(p)+1)}
      rel<-field("relation");ch<-field("characteristics_ch1");title<-one(field("title"))
      m<-regmatches(title,regexec("^(Young|Old) Microglia ([1-4]), AB42([+-]) \\[(DH[0-9]+b)\\]$",title))[[1]]
      ck(length(m)==5 && paste0("age: ",m[2])%in%ch && "genotype: WT"%in%ch &&
          grepl("2.5uM of amyloid-beta 1-42 for 2 hours",one(field("treatment_protocol_ch1")),fixed=TRUE),"Sort/exposure mismatch")
      data.frame(GSM=one(field("geo_accession")),title=title,library=m[5],age=m[2],months=ifelse(m[2]=="Young",2,18),
        fraction=ifelse(m[4]=="+","Positive","Negative"),biosample=sub("^.*/","",one(grep("BioSample:",rel,value=TRUE))),
        SRX=sub("^.*=","",one(grep("SRA:",rel,value=TRUE))),treatment_attribute=as.integer(any(startsWith(ch,"treatment: "))))
    }
    sm<-do.call(rbind,lapply(seq_along(starts),parse1))
    field2<-function(key){x<-one(matmeta[startsWith(matmeta,paste0("!Sample_",key,"\t"))]);gsub('"','',strsplit(x,"\t",fixed=TRUE)[[1]][-1],fixed=TRUE)}
    ck(nrow(sm)==16&&!anyDuplicated(sm$library)&&identical(sm$title,field2("title"))&&identical(sm$GSM,field2("geo_accession")),"GEO manifest mismatch")
    for(k in intersect(names(index),names(sm)))ck(all(sm[[k]]==index[[k]]),"Audited key differs: ",k)
    sm$runs<-index$runs;sm$spots<-index$spots
    if(file.exists(fn("Sources.csv"))){
      sra<-read.csv(fn("PRJNA847625_RunInfo.csv"));ena<-read.delim(fn("PRJNA847625_runs.tsv"))
      ck(nrow(sra)==64 && !anyDuplicated(sra$Run)&&nrow(ena)==64&&setequal(sra$Run,ena$run_accession)&&
         all(is.na(sra$Subject_ID)|sra$Subject_ID==""),"Inspect SRA unit identifiers")
      for(i in seq_len(16)){
        e<-ena[ena$sample_alias==sm$GSM[i],];u<-sra[match(e$run_accession,sra$Run),]
        ck(nrow(e)==4&&all(e$sample_title==sm$title[i])&&all(u$LibraryName==sm$GSM[i])&&
           all(u$BioSample==sm$biosample[i])&&all(u$Experiment==sm$SRX[i])&&sum(u$spots)==sm$spots[i],"Run mismatch")
        x<-trimws(readLines(fn(paste0("biosamples/",sm$biosample[i],".xml")),warn=FALSE))
        tags<-grep("^<TAG>",x,value=TRUE)
        ck(paste0("<TITLE>",sm$title[i],"</TITLE>")%in%x&&length(tags)==index$n_attributes[i]&&
           !any(grepl("pool|individual|animal|subject|replicate",tags,ignore.case=TRUE)),"Review BioSample keys before analysis")
      }
      mb<-read.csv(fn("R1_branch_membership.csv"));mb<-subset(mb,min_nuclei==20&scope=="All")
      mg<-read.delim(fn("HOM_ProteinCoding.rpt"),header=FALSE,quote="",fill=TRUE)
      for(i in 1:4){
        h<-ortho$human[i];u<-mg[mg$V5==h & !is.na(mg$V5),]
        js<-paste(readLines(fn(paste0("Compara/",h,".json")),warn=FALSE),collapse="")
        ck(nrow(u)==1&&sum(mg$V2==genes[i],na.rm=TRUE)==1&&u$V2==genes[i]&&u$V1==ortho$MGI[i]&&
          all(vapply(c(ortho$human_Ensembl[i],ortho$mouse_Ensembl[i],"ortholog_one2one"),function(a)grepl(a,js,fixed=TRUE),logical(1))),"Check orthology: ",h)
        b0<-ortho$branch[i]
        ck(paste(ortho$human[ortho$branch==b0],collapse="|")==one(mb$locked_all20[mb$branch==b0]),"Branch mismatch")
      }
    }
    sm$group<-match(paste(sm$months,sm$fraction),c("2 Negative","2 Positive","18 Negative","18 Positive"))
    sm<-sm[order(sm$group,sm$GSM),]; rownames(sm)<-NULL
    ck(all(table(sm$group)==4)&&!anyNA(sm$group),"Group sizes")
    sm$label<-as.integer(sub("b","",sub("DH","",sm$library)))
    ck(setequal(sm$label,1:16),"DH labels")
    groups<-data.frame(group=1:4,months=c(2,2,18,18),fraction=rep(c("Negative","Positive"),2))
    idx<-split(seq_len(nrow(sm)),sm$group)
    tab(sm,"01_Library_crosswalk");tab(ortho,"02_Orthology")
    readTPM<-function(f){
      con<-gzfile(f,"rt");on.exit(close(con))
      read.delim(con,check.names=FALSE,quote="",comment.char="",na.strings=character(0),colClasses=c("character",rep("numeric",16)))
    }
    raw<-readTPM(fn(files[3]))
    ck(nrow(raw)==35869&&ncol(raw)==17&&identical(names(raw)[1],"Feature")&&setequal(names(raw)[-1],sm$library),"Unexpected GSE205803 matrix")
    mat<-as.matrix(raw[,sm$library]);rownames(mat)<-raw$Feature
    ck(all(is.finite(mat))&&min(mat)>=0 && all(abs(colSums(mat)-1e6)<10),"TPM QC failed")
    keep<-nzchar(raw$Feature)&!duplicated(raw$Feature)&!duplicated(raw$Feature,fromLast=TRUE)
    ck(all(genes%in%raw$Feature[keep]),"A locked gene is missing or nonunique. Do not replace it.")
    v<-t(mat[genes,,drop=FALSE]);ck(all(apply(v,2,sd)>0),"Constant branch gene")
    q<-data.frame(sm[c("library","group")],spots=sm$spots,features=nrow(mat),TPM_sum=colSums(mat),missing=colSums(is.na(mat)),
          zero=colSums(mat==0),positive=colSums(mat>0),ge1=colSums(mat>=1),ge10=colSums(mat>=10),ge100=colSums(mat>=100))
    tab(q,"03_Library_QC")
    cov0<-do.call(rbind,lapply(1:4,function(i){
      a<-v[idx[[i]],]
      data.frame(groups[i,][rep(1,4),],gene=genes,observed=colSums(is.finite(a)),zero=colSums(a==0),
         ge1=colSums(a>=1),minimum=apply(a,2,min),maximum=apply(a,2,max),row.names=NULL)
    }))
    tab(cov0,"04_Gene_coverage")
    note(nrow(mat)," features, ",ncol(mat)," libraries, ",sum(sm$runs)," runs. Locked genes: ",paste(genes,collapse=", "))
    # All columns receive the same transformation, without group-wise centering.
    offsets<-c(.1,.5,1,2)
    score<-function(k) {
      a<-log2(v+k); z<-scale(a); m<-rowMeans(z[,1:2])
      ck(sd(m)>0,"M3 variance is zero")
      M3<-as.numeric(scale(m));M4<-z[,3];M1<-z[,4]
      S<-data.frame(M3,M4,M1,D34=M3-M4,D14=M1-M4)
      L<-data.frame(D34=(a[,1]+a[,2])/2-a[,3],D14=a[,4]-a[,3])
      list(log=a,Z=z,S=S,L=L,reference=data.frame(offset=k,item=c(genes,"mean_z_M3"),center=c(colMeans(a),mean(m)),scale=c(apply(a,2,sd),sd(m))))
    }
    ss<-lapply(offsets,score); s0<-ss[[3]]; sc<-s0$S
    tab(do.call(rbind,lapply(ss,"[[","reference")),"05_Reference_values")
    id<-sm[,c("GSM","library","group","months","fraction")]
    tab(cbind(id,v),"06_TPM")
    tab(cbind(id,s0$log),"07_log2_TPM_plus1")
    tab(cbind(id,s0$Z,sc),"08_Scores")
    smry<-function(x,unit,k=1){
      do.call(rbind,lapply(1:4,function(g){
        a<-x[idx[[g]],,drop=FALSE];zz<-t(apply(a,2,quantile,probs=c(0,.25,.5,.75,1),type=7))
        colnames(zz)<-c("min","q1","median","q3","max")
        data.frame(groups[g,][rep(1,ncol(a)),],measure=colnames(a),unit=unit,offset=k,n=nrow(a),zz,mean=colMeans(a),sd=apply(a,2,sd),row.names=NULL)
      }))
    }
    summary0<-rbind(smry(v,"TPM",NA_real_),smry(sc,"score"))
    tab(summary0,"09_Group_distributions")
    sens<-do.call(rbind,lapply(1:4,function(i)rbind(smry(ss[[i]]$S[,4:5],"score",offsets[i]),smry(ss[[i]]$L,"log2_difference",offsets[i]))))
    tab(sens,"10_Offset_summaries")
    tab(do.call(rbind,lapply(1:4,function(i)data.frame(id,offset=offsets[i],ss[[i]]$S[,4:5],log_D34=ss[[i]]$L$D34,log_D14=ss[[i]]$L$D14))),"11_Offset_scores")
    # PCA and Pearson correlations are diagnostics, never used to impute pairs or exclude a library.
    use<-keep & !raw$Feature%in%genes & rowSums(mat>=1)>=4 & apply(mat,1,function(x)diff(range(x))>0)
    y<-t(log2(1+mat[use,])); np<-ncol(y)
    pc<-prcomp(y,center=TRUE,scale.=FALSE,retx=TRUE,rank.=15)
    pcs<-pc$x[,1:15,drop=FALSE]
    # Choose a reproducible axis orientation. Signs have no biological interpretation.
    for(k in seq_len(ncol(pcs)))if(pcs[which.max(abs(pcs[,k])),k]<0)pcs[,k]<- -pcs[,k]
    pcvar<-100*pc$sdev[1:15]^2/sum(pc$sdev^2)
    paircor<-cor(t(y))
    tab(cbind(id,pcs),"12_PCA_scores")
    tab(data.frame(features=np,component=1:15,percent=pcvar,cumulative=cumsum(pcvar),rho_ge1=apply(pcs,2,cor,y=q$ge1,method="spearman"),
        rho_spots=apply(pcs,2,cor,y=q$spots,method="spearman")),"13_PCA_diagnostics")
    tab(data.frame(library=sm$library,paircor,check.names=FALSE),"14_Profile_correlations")
    tab(data.frame(feature=rownames(mat),included=use),"15_PCA_features")
    note("PCA features ",np,". PC1 ",round(pcvar[1],2),"%, PC2 ",round(pcvar[2],2),"%")
    # Reserved inference requires documented sample relations. Never create a map from GEO numbering.
    contrasts<-c("D34","D14")
    planned<-data.frame(contrast=rep(contrasts,each=2),term=rep(c("equal_age_uptake","old_minus_young_uptake"),2),
       status="NOT_RUN_UNVERIFIED_UNITS",units=NA_integer_,estimate=NA_real_,SE=NA_real_,df=NA_real_,lo95=NA_real_,hi95=NA_real_,p=NA_real_,BH4=NA_real_)
    tab(planned,"16_Public_test_status")
    blank<-data.frame(GSM=sm$GSM,unit="",design="",source="",verified="",stringsAsFactors=FALSE)
    write.csv(blank,file.path(out,"Unit_map_template.csv"),row.names=FALSE)
    fit_verified<-function(key,Y){
      ck(identical(sort(key$GSM),sort(sm$GSM)) && nrow(key)==16 && !anyDuplicated(key$GSM) &&
         all(names(blank)%in%names(key)),"A full 16-library design key is required")
      key<-key[match(sm$GSM,key$GSM),names(blank)]
      ck(!anyNA(key)&&all(key$verified=="YES")&&all(nchar(trimws(key$source))>=6)&&
         all(nzchar(trimws(key$unit)))&&all(trimws(key$unit)==key$unit),"Unverified design, empty ID or missing source")
      mode<-one(unique(key$design))
      ck(mode%in%c("PAIRED","INDEPENDENT"),"Expected PAIRED or INDEPENDENT")
      age<-ifelse(sm$months==18,.5,-.5);uptake<-ifelse(sm$fraction=="Positive",.5,-.5)
      if(mode=="PAIRED"){
        ip<-which(uptake>0);im<-which(uptake<0)
        ck(!anyDuplicated(key$unit[ip])&&!anyDuplicated(key$unit[im])&&setequal(key$unit[ip],key$unit[im]),"Need one + and one - library per pool")
        im<-im[match(key$unit[ip],key$unit[im])]
        ck(all(age[ip]==age[im]),"Cross-age pairing is forbidden")
        X<-cbind(intercept=1,age=age[ip]);resp<-Y[ip,]-Y[im,];jj<-1:2
      }else{
        ck(!anyDuplicated(key$unit),"Independent design requires distinct sources")
        X<-cbind(intercept=1,age,uptake,interaction=age*uptake);resp<-Y;jj<-3:4
      }
      ans<-planned;nn<-nrow(X);df<-nn-ncol(X);Z<-solve(crossprod(X),t(X))
      h<-rowSums(X*t(Z));ck(max(h)<1,"Non-estimable leverage")
      for(j in 1:2){
        b<-Z%*%resp[,j];e<-c(resp[,j]-X%*%b)/(1-h)
        se<-sqrt(rowSums(sweep(Z,2,e,"*")^2))[jj];bt<-b[jj]
        ck(all(is.finite(se)&se>0),"Non-estimable uncertainty")
        ii<-(2*j-1):(2*j)
        ans[ii,c("estimate","SE","df","lo95","hi95","p")]<-data.frame(bt,se,df,bt-qt(.975,df)*se,bt+qt(.975,df)*se,2*pt(-abs(bt/se),df))
      }
      ans$units<-nn;ans$status<-paste0("DOCUMENTED_",mode);ans$BH4<-p.adjust(ans$p,"BH",n=4)
      ans
    }
    externalKey<-Sys.getenv("AD9_R5_VERIFIED_MAP","")
    if(nzchar(externalKey)){
      key<-read.csv(externalKey,colClasses="character",fileEncoding="UTF-8-BOM")
      tests<-fit_verified(key,as.matrix(sc[,contrasts]))
      kap<-file.path(out,"Additional_design");dir.create(kap)
      write.csv(tests,file.path(kap,"Verified_tests.csv"),row.names=FALSE)
      write.csv(key,file.path(kap,"Design_key.csv"),row.names=FALSE)
      note("Additional documented design analyzed separately. Public figure and manuscript remain descriptive.")
    }
    note("Public evidence: no validated pool crosswalk. All four planned tests are unavailable.")
    # ---- Figure 5 / Figure S5. All graphical elements are drawn from model output. ----
    W <- 510; fac <- 1
    ink <- "#132B3C"; subtle <- "#3F515D"; muted <- "#6A8190"; hair <- "#D2DEE3"
    teal <- "#00766F"; navy <- "#265D99"; rust <- "#BC5023"; purple <- "#774D86"
    wht <- "#FFFFFF"; gray <- "#F1F5F7"
    agecols <- c(young=navy,old=rust)
    dcols <- c(D34=teal,D14=purple)
    ramp <- function(cols,n=161L) grDevices::colorRampPalette(cols,space="Lab")(n)
    div <- ramp(c("#184981","#75AED0","#F7F8F6","#F2AF77","#A03621"))
    cool <- ramp(c("#F2F7F9","#B7DCE3","#428FA9","#13365B"))
    coldiv <- function(z,r) div[1L+round(pmin(1,pmax(0,(z+r)/(2*r)))*160)]
    znum <- function(x,dig=2) {
      z <- sprintf(paste0("%.",dig,"f"),x)
      z[is.finite(x)&abs(x)<.5*10^(-dig)] <- sprintf(paste0("%.",dig,"f"),0)
      sub("^-","−",z)
    }
    fmtp <- function(x) ifelse(is.na(x),"NA",ifelse(x<.001,"<0.001",sprintf("%.3f",x)))
    ci <- function(lo,hi,d=2)paste0("[",znum(lo,d),", ",znum(hi,d),"]")
    fmtN <- function(x)formatC(as.integer(x),format="d",big.mark=",")
    alpha <- function(x,a) grDevices::adjustcolor(x,alpha.f=a)
    U <- function(x)grid::unit(x,"native")
    pts <- function(x)grid::unit(x*fac/72,"inches")
    tx <- function(x,y,s,sz=6.45,col=ink,face="plain",align="left",rot=0) {
      grid::grid.text(s,U(x),U(y),just=c(align,"centre"),rot=rot,
        gp=grid::gpar(fontfamily="sans",fontsize=sz*fac,fontface=face,col=col))
    }
    mid <- function(x,y,s,sz=6.45,col=ink,face="plain")tx(x,y,s,sz,col,face,"centre")
    rt <- function(x,y,s,sz=6.45,col=ink,face="plain")tx(x,y,s,sz,col,face,"right")
    ln <- function(x,y,x1,y1,col=hair,lw=.8,lt=1)grid::grid.segments(U(x),U(y),U(x1),U(y1),
                    gp=grid::gpar(col=col,lwd=lw*fac,lty=lt,lineend="round"))
    box <- function(x,y,w,h,fill,border=NA,lw=.5)grid::grid.rect(U(x),U(y),pts(w),pts(h),
                    gp=grid::gpar(fill=fill,col=border,lwd=lw*fac))
    dot <- function(x,y,r,col,border=NA,lw=.6)grid::grid.circle(U(x),U(y),r=pts(r),
                    gp=grid::gpar(fill=col,col=border,lwd=lw*fac))
    poly <- function(x,y,fill,col=NA,lw=.6)grid::grid.polygon(U(x),U(y),gp=grid::gpar(fill=fill,col=col,lwd=lw*fac))
    curve <- function(x,y,col,lw=.9)grid::grid.lines(U(x),U(y),gp=grid::gpar(col=col,lwd=lw*fac,linejoin="round"))
    diamond <- function(x,y,r,fill,border=wht,lw=.8)poly(x+c(-r,0,r,0),y+c(0,-r,r*0,r),fill,border,lw)
    stripe <- function(x,y,w,h,cl){z <- length(cl);box(x+(seq_len(z)-.5)*w/z,y,w/z+.12,h,cl)}
    push <- function(x,y,w,h)grid::pushViewport(grid::viewport(x=pts(x),y=grid::unit(1,"npc")-pts(y),
           width=pts(w),height=pts(h),just=c("left","top"),xscale=c(0,w),yscale=c(h,0)))
    place <- function(fn,x,y,w,h){push(x,y,w,h);fn();grid::popViewport()}
    upper <- FALSE
    headp <- function(letter,title){
      tx(0,4,if(upper)toupper(letter) else letter,9.25,"#111920","bold")
      tx(11,4,title,7.65,ink,"bold")
    }
    geneCol <- c(NAMPT="#006F68",KYNU="#784989")
    pct <- function(v) sprintf("%.1f%%",100*v)
    signedN <- function(v,nd=2)ifelse(round(v,nd)>0,paste0("+",znum(v,nd)),znum(v,nd))
    ac<-c(navy,navy,rust,rust);cc<-ac[sm$group]
    cl<-c("2 mo  −","2 mo  +","18 mo  −","18 mo  +")
    glab<-c("2 months   Aβ42−","2 months   Aβ42+","18 months   Aβ42−","18 months   Aβ42+")
    solid<-sm$fraction=="Positive"
    pts5<-function(x,y,j=1:16,r=2.1){
      dot(x,y,r,ifelse(solid[j],cc[j],wht),cc[j],.86)
    }
    bar<-function(x,y,w,col=hair)ln(x,y,x+w,y,col,.68)
    tick<-function(x,y,z)mid(x,y,z,5.8,subtle)
    tics<-function(x0,x1,y,lo,hi,by,nd=0,over=FALSE){
      z<-seq(lo,hi,by);xx<-x0+(z-lo)/(hi-lo)*(x1-x0)
      bar(x0,y,x1-x0)
      for(j in seq_along(z)){ln(xx[j],y,xx[j],y+2,hair,.65);tick(xx[j],y+6,znum(z[j],nd))}
    }
    fc<-function(a,b,c,d)function(x)c+(x-a)*(d-c)/(b-a)
    key5<-function(x,y){
      dot(x,y,2.1,wht,ink,1);tx(x+5,y,"Aβ42−",6);dot(x+35,y,2.1,ink,ink);tx(x+40,y,"Aβ42+",6)
    }
    # A deterministic dodge perpendicular to the value axis, no random jitter.
    dodge<-function(x,r=1.6){
      zz<-rep(0,length(x))
      for(k in order(x)){
        near<-which(abs(x-x[k])<r*2.14)
        prev<-intersect(near,head(order(x),match(k,order(x))-1L))
        opts<-c(0,-1,1,-2,2)*(r*2.14)
        zz[k]<-opts[which(vapply(opts,function(t)all((t-zz[prev])^2+(x[k]-x[prev])^2>=(r*2.10)^2),logical(1)))[1]]
      }
      (zz-mean(range(zz)))
    }
    # Panel a. The display rank is recomputed for each gene, never for each group.
    # The vertical scale remains the original z score. Ties, if present, use DH number.
    gmed<-sapply(idx,function(i)apply(v[i,,drop=FALSE],2,median))
    glyph<-function(x,y,g,sz=2)dot(x,y,sz,if(g%%2==1)wht else ac[g],ac[g],1.1)
    rank5<-vapply(1:4,function(k)order(order(s0$Z[,k],as.integer(sm$label))),integer(16))
    x5a<-40.8+(rank5-1)*10.55
    base5a<-c(54,90,126,162)
    y5a<-matrix(rep(base5a,each=16),16)-6.2*s0$Z
    ck(max(abs(s0$Z))<2.1,"Review the common z range in a.")
    p5a<-function(){
      headp("a","Gene expression ranked across libraries")
      tx(0,16,"GSE205803   ·   Mouse microglia   ·   2.5 µM Aβ42 for 2 h",6.36,subtle)
      tx(0,29,"2 months",6.5,navy,"bold")
      tx(37,29,"18 months",6.5,rust,"bold")
      key5(83,29)
      dot(160.2,29,3.8,wht,ink,.85);mid(160.2,29,"1",5.5,ink,"bold");rt(205,29,"DH library ID",6.12,subtle)
      for(k in 1:4){
        yt<-base5a[k]
        if(k>1)bar(0,yt-18,205)
        tx(0,yt,genes[k],6.8,ink,"bold.italic")
        for(t in c(-2,0,2)){
          y<-yt-6.2*t
          rt(33.4,y,signedN(t,0),5.68,subtle)
          ln(36,y,204.5,y,if(t==0)"#8CA2AE" else "#E1E9ED",if(t==0).88 else .52,if(t==0)1 else "22")
        }
        x<-x5a[,k];y<-y5a[,k]
        for(i in 1:16)ln(x[i],yt,x[i],y[i],alpha(cc[i],.77),1.27)
        pts5(x,y,1:16,4.39)
        mid(x,y+.06,sm$label,5.8,ifelse(solid,wht,cc),"bold")
      }
      tx(0,184,"Gene z score",6.0,subtle,"bold")
      tx(48,184,"Lowest",6.0,subtle)
      ln(72,184,92,184,muted,.72);mid(124,184,"Rank within gene",6.05,subtle);ln(156,184,177,184,muted,.72);poly(c(177,181,177),c(182.6,184,185.4),muted)
      rt(205,184,"Highest",6.0,subtle)
    }
    # One bar per library, in the order used in panel d. Each gene has a labelled scale from zero.
    p5b<-function(){
      headp("b","Expression in transcripts per million")
      rt(280,4,"4 libraries per group",6.33,subtle)
      tx(0,17,"Gene",6.32,subtle,"bold")
      tx(0,27,"TPM scale",5.99,subtle)
      for(age in 1:2){
        x<-40+(age-1)*122
        mid(x+59,16,if(age==1)"2 months" else "18 months",6.61,ac[2*age],"bold")
        bar(x,21,118,ac[2*age])
      }
      for(g in 1:4){
        x<-40+(g-1)*61
        glyph(x+5.7,27,g,1.82)
        tx(x+10,27,if(g%%2)"Aβ42−" else "Aβ42+",6.16,ac[g],"bold")
        mid(x+44,27,"Median",5.85,subtle)
      }
      vmax<-c(8,16,64,220)
      for(k in 1:4){
        y<-38.85+(k-1)*18.15
        tx(0,y-3.5,genes[k],6.96,ink,"bold.italic")
        tx(0,y+4.1,paste0("0–",vmax[k]),5.88,subtle)
        if(k<4)bar(0,y+9,280,"#D9E2E6")
        for(g in 1:4){
          x<-40+(g-1)*61
          h<-13.85*v[idx[[g]],k]/vmax[k]
          xx<-x+4.0+6.22*(0:3)
          box(xx,y+6.8-h/2,4.36,h,if(g%%2==1)alpha(ac[g],.18) else ac[g],ac[g],.63)
          bar(x+.7,y+6.8,25.35,muted)
          mid(x+44,y,znum(gmed[k,g]),6.65,ink)
        }
      }
    }
    # Score schematic. The connectors represent arithmetic, not biological flow.
    p5c<-function(){
      headp("c","How M4 enters both contrasts")
      rt(280,4,"Across all 16 libraries",6.14,subtle)
      # Scores enter from the left. Smooth connectors split M4 to both subtractions.
      link<-function(x0,y0,x1,y1,co,w=1.25){
         t<-seq(0,1,length.out=60);f<-t^2*(3-2*t)
         curve(x0+t*(x1-x0),y0+f*(y1-y0),co,w)
      }
      y<-c(21,43,65)
      for(k in 1:3){
        co<-c(teal,ink,purple)[k]
        lab<-c("Kynu, Haao","Qprt","Nampt")[k]
        mid(23,y[k],lab,6.97,co,"bold.italic")
        ln(48,y[k],100,y[k],alpha(co,.63),1.1)
        if(k==1){
          box(74,y[k],43,9,wht)
          mid(74,y[k],"Rescale mean z",5.85,subtle)
        }else{box(74,y[k],27,9,wht);mid(74,y[k],"z score",5.97,subtle)}
        box(113,y[k],24,13,alpha(co,.11),alpha(co,.44),.65)
        mid(113,y[k],c("M3","M4","M1")[k],7.2,co,"bold")
      }
      for(k in 1:2){
        co<-c(teal,purple)[k];y1<-c(30,56)[k]
        sg<-if(k==1)1 else -1
        link(125,y[2*k-1],174,y1-4*sg,co,1.57)
        link(125,y[2],174,y1+4*sg,muted,1.24)
        for(z in c(-1,1)){
          cy<-y1+z*4*sg;c1<-if(z<0)co else ink
          dot(177,cy,3.45,wht,c1,.86);ln(175.5,cy,178.5,cy,c1,1.05)
          if(z<0)ln(177,cy-1.5,177,cy+1.5,co,1.02)
          link(180.4,cy,192,y1,c1,.95)
        }
        box(235.7,y1,86,17,alpha(co,.085))
        box(194,y1,2.2,17,co)
        mid(236,y1,c("D34  =  M3 − M4","D14  =  M1 − M4")[k],7.5,co,"bold")
      }
    }
    # Three branch scores on one scale per library. Dot distances encode within-library differences.
    xd<-38+(0:15)*29.1+rep(0:3,each=4)*3
    yd<-fc(-2.65,2.15,87,31)
    p5d<-function(){
      headp("d","Branch profiles within individual libraries")
      dot(203,4,2.2,teal);tx(209,4,"M3",6.55,teal,"bold")
      diamond(232,4,2.9,ink);tx(238,4,"M4",6.55,ink,"bold")
      box(261,4,4.1,4.1,purple);tx(267,4,"M1",6.55,purple,"bold")
      rt(498,4,"Lines link scores from the same library.",6.28,subtle)
      for(g in 1:4){
        j<-idx[[g]];xc<-mean(xd[j])
        box(xc,55,116,77,alpha(ac[g],.043))
        bar(xc-57.6,20,115.2,ac[g]);mid(xc+4,14.6,glab[g],6.62,ac[g],"bold")
        glyph(xc-31,14.6,g,1.95)
        for(i in j)mid(xd[i],26.2,sm$label[i],6.5,cc[i],"bold")
      }
      tx(0,26.2,"DH ID",6.16,subtle,"bold")
      for(k in -2:2){
        rt(20,yd(k),znum(k,0),6,subtle)
        ln(24,yd(k),498,yd(k),if(k==0)muted else hair,if(k==0).82 else .48,if(k==0)2 else 1)
      }
      tx(5,58.5,"Branch score",6.23,subtle,"bold","centre",90)
      for(i in 1:16){
        x<-xd[i];y<-yd(as.numeric(sc[i,1:3]))
        ln(x-9,y[1],x,y[2],teal,1.48);ln(x,y[2],x+9,y[3],purple,1.48)
        dot(x-9,y[1],2.06,teal,wht,.46);diamond(x,y[2],2.63,ink,wht,.54)
        box(x+9,y[3],3.88,3.88,purple,wht,.48)
        for(k in 1:2){
          n<-sc[i,3+k];y0<-c(97,110)[k];co<-dcols[k]
          box(x,y0,28.35,12.35,alpha(co,.05+abs(n)*.095))
          mid(x,y0,znum(n),6.23,ink,"bold")
        }
      }
      tx(0,97,"D34",6.8,teal,"bold");tx(0,110,"D14",6.8,purple,"bold")
    }
    # Equality of D14 and D34 is equivalent to equality of M1 and M3 because M4 cancels.
    xe<-fc(-1.58,2.2,24,202);ye<-fc(-4.13,2.45,114,23)
    p5e<-function(){
      headp("e","Joint distribution of D34 and D14")
      tx(22,15,"2 mo",6.35,navy,"bold");tx(52,15,"18 mo",6.35,rust,"bold");key5(132,15)
      box(113,68.5,178,91,alpha(teal,.047))
      poly(c(24,202,202,24),c(23,23,ye(2.2),ye(-1.58)), "#F5F0F7")
      for(k in -1:2){ln(xe(k),23,xe(k),114,if(!k)muted else hair,.59,if(!k)2 else 1);tick(xe(k),120,znum(k,0))}
      for(k in -4:2){ln(24,ye(k),202,ye(k),if(!k)muted else hair,.52,if(!k)2 else 1);rt(19,ye(k),znum(k,0),5.84,subtle)}
      ln(xe(-1.58),ye(-1.58),xe(2.2),ye(2.2),muted,.83,3)
      tx(5,69,"D14",6.95,purple,"bold","centre",90);mid(113,129,"D34",6.95,teal,"bold")
      tx(64,29,"M1 > M3",6.23,purple,"bold");rt(198,108,"M3 > M1",6.23,teal,"bold")
      xx<-xe(sc$D34);yy<-ye(sc$D14)
      dx<-c(-7,1,9,9,-6,-9,8,9,-7,9,9,-10,-1,4,10,7)
      dy<-c(-4,8,0,0,-4,-3,1,-3,-5,2,3,0,-8,7,0,-5)
      for(i in 1:16){
        ln(xx[i],yy[i],xx[i]+dx[i]*.53,yy[i]+dy[i]*.53,cc[i],.55)
        mid(xx[i]+dx[i],yy[i]+dy[i],sm$label[i],5.87,cc[i],"bold")
      }
      pts5(xx,yy,1:16,2.18)
    }
    # Range, quartiles and median. No distributional model is fitted to n=4.
    p5f<-function(){
      headp("f","Score distributions by age and fraction")
      tx(0,17,"Score",6.25,subtle,"bold");tx(29,17,"Age / sort",6.25,subtle,"bold")
      mid(128,17,"Range, IQR and median",6.25,subtle,"bold")
      mid(239,17,"Median [Q1, Q3]",6.25,subtle,"bold")
      xp<-fc(-4,2,72,186)
      for(k in 1:2){
        co<-dcols[k];y<-28+(0:3)*11.95+53*(k-1)
        box(11,mean(y),22,46,alpha(co,.105));mid(11,mean(y),contrasts[k],6.87,co,"bold")
        for(j in -4:2)ln(xp(j),y[1]-5.2,xp(j),y[4]+5.2,if(!j)muted else hair,if(!j).82 else .49,if(!j)2 else 1)
        for(g in 1:4){
          z<-sc[idx[[g]],k+3];pt<-quantile(z,seq(0,1,.25),names=FALSE)
          yp<-y[g];xx<-xp(pt)
          tx(29,yp,cl[g],6.41,ac[g],"bold")
          ln(xx[1],yp,xx[5],yp,co,1.07)
          for(t0 in c(1,5))ln(xx[t0],yp-2,xx[t0],yp+2,co,1)
          box(mean(xx[c(2,4)]),yp,xx[4]-xx[2],5.9,if(k==1)"#B9DFDA" else "#E1CFE7",co,.73)
          diamond(xx[3],yp,3.08,co,wht,.58)
          mid(239,yp,paste0(znum(pt[3]),"  ",ci(pt[2],pt[4])),6.48,ink)
        }
      }
      bar(27,72.4,253,hair)
      for(j in -4:2)tick(xp(j),128,znum(j,0))
      ln(195,22,195,122,hair,.68)
    }
    # Diagnostics and measurement scale checks, all based on the same 16 libraries.
    s5a<-function(){
      headp("a","Transcriptome variation")
      tx(0,17,paste0(fmtN(np)," features, excluding the four branch genes"),6.3,subtle)
      tx(33,29,"2 mo",6.25,navy,"bold");tx(62,29,"18 mo",6.25,rust,"bold");key5(145,29)
      xp<-fc(-230,270,30,232);yp<-fc(-95,117,121,39)
      for(k in seq(-200,200,100)){ln(xp(k),38,xp(k),122,if(!k)muted else hair,.48,if(!k)2 else 1);tick(xp(k),129,znum(k,0))}
      for(k in c(-80,-40,0,40,80)){
        ln(30,yp(k),232,yp(k),if(!k)muted else hair,.48,if(!k)2 else 1);rt(25,yp(k),znum(k,0),5.8,subtle)
      }
      tx(5,80,paste0("PC2  (",znum(pcvar[2],1),"%)"),6.35,ink,"bold","centre",90)
      mid(131,140,paste0("PC1  (",znum(pcvar[1],1),"%)"),6.35,ink,"bold")
      xx<-xp(pcs[,1]);yy<-yp(pcs[,2])
      for(j in 1:16){
        hor<-c(6,-6,7,-4,6,6,7,-5,6,8,-8,6,7,7,-8,7)[j]
        ver<-c(-4,-4,3,6,-3,-6,-3,-6,-5,1,3,6,-3,4,-4,-1)[j]
        mid(xx[j]+hor,yy[j]+ver,sm$label[j],5.5,cc[j],"bold")
      }
      pts5(xx,yy,1:16,2)
    }
    s5b<-function(){
      headp("b","PC1 and detected features")
      tx(0,17,"Features with TPM ≥ 1 in each library",6.3,subtle)
      xp<-fc(-230,270,31,232);yp<-fc(19,35.7,121,32)
      for(k in seq(-200,200,100)){ln(xp(k),32,xp(k),122,hair,.48);tick(xp(k),129,znum(k,0))}
      for(k in seq(20,35,5)){
        bar(31,yp(k),201);rt(25,yp(k),k,5.9,subtle)
      }
      tx(6,77,"Features (thousands)",6.5,ink,"bold","centre",90)
      mid(131,140,"PC1",6.35,ink,"bold")
      pts5(xp(pcs[,1]),yp(q$ge1/1000),1:16,2.27)
      tx(124,96,paste0("Spearman ρ = ",znum(cor(q$ge1,pcs[,1],method="spearman"),3)),6.95,teal,"bold")
      tx(124,108,"16 libraries",6.15,subtle)
      for(j in c(which.min(q$ge1),which.max(q$ge1)))mid(xp(pcs[j,1])+ifelse(pcs[j,1]<0,10,-9),yp(q$ge1[j]/1000)+6.4,paste0("DH",sm$label[j]),5.6,cc[j],"bold")
    }
    # Display order only. Average linkage is applied to the original Pearson matrix.
    tree5<-stats::hclust(stats::as.dist(1-paircor),method="average")
    ord<-tree5$order
    row5<-44+(match(seq_len(16),ord)-1)*7.55
    ck(all(sort(ord)==seq_len(16))&&min(paircor)>.55,"Check correlation scale.")
    s5c<-function(){
      headp("c","Transcriptome similarity across libraries")
      tx(0,17,"Average linkage on 1 − r",6.15,subtle)
      tx(0,31,"DH ID",6.1,subtle,"bold")
      xx<-74+row5-44;yy<-row5
      rcol<-function(x)cool[1+round(160*pmax(0,pmin(1,(x-.55)/.45)))]
      xpos<-function(h)47-46*h/max(tree5$height)
      yn<-rep(0,15)
      for(k in 1:15){
        u<-tree5$merge[k,];xp<-xpos(tree5$height[k])
        yc<-sapply(u,function(j)if(j<0)yy[-j] else yn[j])
        xc<-sapply(u,function(j)if(j<0)47 else xpos(tree5$height[j]))
        ln(xp,yc[1],xp,yc[2],subtle,.66)
        ln(rep(xp,2),yc,xc,yc,subtle,.66)
        yn[k]<-mean(yc)
      }
      for(i in 1:16){
        rt(59,yy[i],sm$label[i],5.95,cc[i],"bold")
        mid(xx[i],29,sm$label[i],5.95,cc[i],"bold")
        glyph(64.5,yy[i],sm$group[i],1.62)
        glyph(xx[i],35.5,sm$group[i],1.62)
        for(j in 1:16)box(xx[j],yy[i],7.3,7.3,if(i==j)"#EAF0F2" else rcol(paircor[i,j]))
      }
      tx(196,30,"Pearson r",6.06,ink,"bold")
      for(i in 1:160)box(200,41+(i-1)*.744,5.3,.88,rcol(1-(i-1)/159*.45))
      for(x in c(.55,.70,.85,1))tx(206,41+(1-x)/.45*118,znum(x,2),5.89,subtle)
      bar(1,162,46,subtle)
      for(x in c(0,.1,.2)){
        if(x<max(tree5$height)){
          ln(xpos(x),162,xpos(x),164,subtle,.5)
          tick(xpos(x),168,znum(x,1))
        }
      }
    }
    s5d<-function(){
      headp("d","Transcript coverage and sequencing depth")
      tx(0,17,"Rows follow the library order in c. Each library spans four runs.",6.1,subtle)
      bcl<-c("#DFE6EA","#A0CED0","#348E97","#1B4F76")
      tx(0,29,"TPM",6.2,ink,"bold")
      for(i in 1:4){
        xx<-c(26,49,97,149)[i];box(xx,29,5,5,bcl[i]);tx(xx+5,29,c("0",">0 to <1","1 to <10","≥10")[i],6.1,subtle)
      }
      tx(0,36.6,"DH",5.88,subtle,"bold");mid(92,36.6,"Share of all features",6,ink,"bold")
      mid(214,36.6,"Spots (millions)",6,ink,"bold")
      for(k in c(20,25,30,35))ln(180+4.5*(k-20),40,180+4.5*(k-20),161,hair,.6)
      for(i in 1:16){
        yy<-row5[i]
        rt(9,yy,sm$label[i],5.95,cc[i],"bold");glyph(14,yy,sm$group[i],1.6)
        vec<-c(q$zero[i],q$positive[i]-q$ge1[i],q$ge1[i]-q$ge10[i],q$ge10[i])/nrow(mat)
        pos<-c(0,cumsum(vec))*144+21
        for(k in 1:4)box(mean(pos[k:(k+1)]),yy,diff(pos)[k],6.1,bcl[k])
        x<-180+4.5*(q$spots[i]/1e6-20)
        ln(180,yy,x,yy,alpha(cc[i],.47),.88);pts5(x,yy,i,1.87)
      }
      for(k in 0:4)tick(21+36*k,167,paste0(25*k,"%"))
      for(k in 0:3)tick(180+22.5*k,167,20+k*5)
    }
    s5e<-function(){
      headp("e","Sensitivity to the log offset")
      tx(0,17,"Group medians after rescaling all 16 libraries",6.25,subtle)
      tx(0,38,"Age / sort",6,ink,"bold")
      for(g in 1:4)tx(0,48+(g-1)*14,cl[g],6.05,ac[g],"bold")
      for(k in 1:2){
        xx<-45+96*(k-1);hh<-contrasts[k]
        mid(xx+39,30,hh,6.5,dcols[k],"bold")
        for(i in 1:4){
          x<-xx+(i-1)*22.45+5
          mid(x,39,offsets[i],5.9,if(i==3)ink else subtle,if(i==3)"bold" else "plain")
          for(g in 1:4){
            a<-sens$median[sens$offset==offsets[i]&sens$measure==hh&sens$unit=="score"&sens$group==g]
            yy<-48+(g-1)*14;box(x,yy,21.9,13.45,coldiv(a,2))
            mid(x,yy,znum(a,2),5.92,if(abs(a)>1.16)wht else ink,if(i==3)"bold" else "plain")
          }
        }
        box(xx+5+2*22.45,69,22.3,55.8,NA,dcols[k],1.03)
      }
      tx(0,106,"Offset in log₂(TPM + offset)",5.85,subtle)
      stripe(145,106,72,4.5,div);rt(142,106,"−2",5.6,subtle);mid(181,106,"0",5.15);tx(220,106,"+2",5.6,subtle)
      tx(0,117,"Outlined columns use the primary offset of 1.",6.02,subtle)
    }
    s5f<-function(){
      headp("f","Contrasts without standardization")
      tx(0,17,"Within-library differences in log₂(TPM + 1)",6.2,subtle)
      for(g in 1:4)tx(0,48+(g-1)*14,cl[g],6.08,ac[g],"bold")
      tx(0,32,"Age / sort",6,ink,"bold")
      for(k in 1:2){
        x0<-43+105*(k-1);xp<-if(k==1)fc(-3.5,-.5,x0,x0+84) else fc(1,4.5,x0,x0+84)
        mid(x0+42,32,c("D34","D14")[k],6.59,dcols[k],"bold")
        for(h in if(k==1) -3:-1 else 1:4){
          ln(xp(h),40,xp(h),96,hair,.6)
          tick(xp(h),102,znum(h,0))
        }
        for(g in 1:4){
          y<-48+(g-1)*14;j<-idx[[g]];x<-xp(s0$L[j,k])
          bar(x0,y,84,"#E1E9EE");pts5(x,y+dodge(x,1.65),j,1.65)
          ln(median(x),y-5,median(x),y+5,ink,1.16)
        }
      }
      tx(0,117,"Black ticks mark medians. Axes differ by contrast.",6.02,subtle)
    }
    coords<-rbind(c(6,5,205,187),c(224,5,280,103),c(224,120,280,72),c(6,207,498,117),
      c(6,339,205,133),c(224,339,280,133),
      c(6,5,238,143),c(264,5,240,143),c(6,164,225,171),c(248,164,256,171),
      c(6,351,235,122),c(261,351,243,122))
    fns<-list(p5a,p5b,p5c,p5d,p5e,p5f,s5a,s5b,s5c,s5d,s5e,s5f)
    ids0<-c(paste0("Figure5",letters[1:6]),paste0("FigureS5",letters[1:6]))
    compose<-function(supp=FALSE){
      for(i in (if(supp)7:12 else 1:6))place(fns[[i]],coords[i,1],coords[i,2],coords[i,3],coords[i,4])
      for(y in if(supp)c(155,342) else c(199,331))bar(6,y,498,hair)
      if(!supp){bar(224,113,280,hair);ln(217,5,217,192,hair,.62);ln(217,339,217,472,hair,.62)}
    }
    draw <- function(nm,fn,w,h,type){
      path <- file.path(fd,paste0(nm,"_v3.3",switch(type,pdf=".pdf",png="_300dpi.png",tiff="_600dpi.tiff")))
      wi <- w*fac/72;hi <- h*fac/72
      if(type=="pdf")grDevices::cairo_pdf(path,width=wi,height=hi,bg="white",family="sans",fallback_resolution=600)
      if(type=="png")grDevices::png(path,width=wi,height=hi,units="in",res=300,bg="white",type="cairo")
      if(type=="tiff")grDevices::tiff(path,width=wi,height=hi,units="in",res=600,bg="white",type="cairo",compression="lzw")
      on.exit(grDevices::dev.off());grid::grid.newpage();push(0,0,w,h);fn();grid::popViewport()
    }
    for(t0 in c("pdf","png","tiff")){
      note("Export ",t0," | main, supplement and twelve panels")
      draw("Figure5",function()compose(FALSE),W,478,t0)
      draw("FigureS5",function()compose(TRUE),W,478,t0)
      for(j in seq_along(fns)){
        wj <- coords[j,3];hj <- coords[j,4]
        draw(file.path("Panels",ids0[j]),function()place(fns[[j]],5,4,wj,hj),wj+10,hj+8,t0)
      }
    }
    upper <- TRUE
    dir.create(file.path(share,"Uppercase"),showWarnings=FALSE)
    for(t0 in c("pdf","png","tiff")){
      draw("../Uppercase/Figure5A-F",function()compose(FALSE),W,478,t0)
      draw("../Uppercase/FigureS5A-F",function()compose(TRUE),W,478,t0)
    }
    upper <- FALSE
    tab(data.frame(panel=ids0,data=c("01, 05, 08","06, 09","02, 05, 08","08","08","08, 09","12, 13, 15","03, 12, 13","14, 15, 19","01, 03, 19","10, 11","11"),
      quantity=c("Gene z scores ranked separately across 16 libraries","TPM and medians","Score definitions","Branch profiles and contrasts","Joint scores and equality line","Range and quartiles","PCA","Feature coverage","Profile correlations","TPM bins and spots","Offset medians","Unscaled differences")),"17_Panel_index")
    desc<-data.frame(item=c("Source","RNA-seq pooling","Conflicting wording","Exposure","SRA","BioSamples","Pair link","Independent fractions","Public analysis","Cross-species scale"),
       evidence=c("Thomas et al., Fig. 3 and GSE205803","Fig. 3 reports three male mice per replicate and four replicates per group.",
       "The Methods give an ambiguous count for young and old mice. Total animals and numbers of independent pools are not reconstructed.",
       "All 16 treatment protocols specify the same incubation. Only eight records have an additional treatment attribute.",
       "Four runs per library. The 64 runs are never analyzed as replicates.",
       "16 identifiers correspond to sorted libraries. Attributes contain no common source pool ID.",
       "Origin of each positive/negative library pair cannot be verified. Numeric titles and order are insufficient.",
       "Separate independent source pools are also unverified.","Four distributions only. No P or adjusted P values.",
       "Fixed members from Sun MIN20. Score scaling internal to the 16 mouse libraries."))
    tab(desc,"18_Design_evidence")
    tab(data.frame(order=1:16,sm[ord,c("GSM","library","months","fraction")],DH=sm$label[ord],
        features_ge1=q$ge1[ord],spots=q$spots[ord]),"19_S5_display_order")
    getmed<-function(g,k)one(summary0$median[summary0$group==g&summary0$measure==k])
    zpair<-function(k,g,nd=2)paste(znum(sapply(g,getmed,k=k),nd),collapse=" versus ")
    low<-which.min(sc$D14)
    ck(sm$library[low]=="DH11b"&&sm$group[low]==4,"Review narrative if source data change")
    rPC<-cor(q$ge1,pcs[,1],method="spearman")
    txt<-c("Microglial branch scores in mouse Aβ42 uptake fractions",
    paste0("In GSE205803, we examined 16 RNA sequencing libraries from mouse microglia sorted by Aβ42 fluorescence after a common two-hour exposure. Each combination of age (2 or 18 months) and fraction (Aβ42− or Aβ42+) contained four libraries. All four mouse orthologues of the human branch genes had measurable expression in every library (Fig. 5a,b)."),
    paste0("Median Qprt expression was lower in the positive than in the negative fraction at both ages (",zpair("Qprt",2:1)," TPM at 2 months and ",zpair("Qprt",4:3)," TPM at 18 months). On a common mouse scale, median D34, the Kynu and Haao score minus the Qprt score, was ",zpair("D34",2:1)," at 2 months and ",zpair("D34",4:3)," at 18 months. The D34 ranges overlapped at both ages (Fig. 5c–f)."),
    paste0("For D14, the Nampt score minus the Qprt score, the corresponding medians were ",zpair("D14",2:1)," at 2 months and ",zpair("D14",4:3)," at 18 months. The four D14 values in the older positive fraction ranged from ",znum(min(sc$D14[idx[[4]]]),2)," to ",znum(max(sc$D14[idx[[4]]]),2),". The lowest value occurred in library ",sm$library[low],", with ",znum(v[low,"Qprt"],2)," TPM for Qprt and ",znum(v[low,"Nampt"],2)," TPM for Nampt (Fig. 5b,d–f)."),
    paste0("After exclusion of the four genes, the first principal component accounted for ",znum(pcvar[1],1),"% of transcriptome variance and tracked the number of features with TPM ≥ 1 (Spearman ρ = ",znum(rPC,3),", Fig. S5a–d). At each of the four log offsets, median D34 was higher in the positive fraction at both ages (Fig. S5e). Figure S5f shows the corresponding unstandardized contrasts."),
    "The public records did not establish which fractions shared a source pool or whether they came from independent pools. We therefore report the four distributions without testing uptake status or its interaction with age.")
    put(txt,"Result5_EN")
    legends<-c("Figure 5. Metabolic branch expression in mouse microglia sorted by Aβ42 fluorescence.",
      "a  Microglia from mice aged 2 (blue) or 18 months (orange) were sorted after 2 h of exposure to 2.5 µM Aβ42. Open and filled symbols denote negative and positive fractions. For each gene, the 16 libraries are ordered from lowest to highest expression. Dot height shows the z score of log₂(TPM + 1) across libraries. Numbers identify DH libraries, so the same library can occupy different ranks across rows.",
      "b  Bars show transcripts per million (TPM) in ascending DH order within each group, as in d. Each row has its own scale. Numbers show group medians.",
      "c  M3 is the restandardized mean of the Kynu and Haao z scores. M4 and M1 are the Qprt and Nampt z scores. Both contrasts subtract M4.",
      "d  Each profile links M3 (circle), M4 (diamond) and M1 (square) within a single library. Shading intensity tracks the absolute value of each contrast. Numbers retain the sign.",
      "e  Each point represents one library. The dotted line marks D14 = D34, where M1 equals M3. The dashed lines mark zero.",
      "f  Diamonds show medians, boxes span quartiles and whiskers span the observed range. Each group contains four libraries. Pool identities were unavailable for matching fractions.",
      "Figure S5. Transcriptome variation, library coverage and sensitivity to score construction.",
      "a  Principal component analysis (PCA) of log₂(TPM + 1) after excluding the four branch genes. Numbers denote DH library identifiers. Blue and orange indicate 2 and 18 months. Open and filled symbols indicate Aβ42− and Aβ42+, respectively.",
      "b  PC1 versus the number of features at or above 1 TPM. The Spearman coefficient summarizes these 16 libraries. Labels identify the two extremes of coverage.",
      "c  Pearson correlations across log expression profiles. The dendrogram orders both axes by average linkage on 1 − r. Grey diagonal cells omit self-correlations. Age and fraction symbols follow a.",
      "d  Bars show the fraction of features in each TPM interval. Points show sequencing spots summed across four runs per library. Rows align with c.",
      "e  Median scores at four offsets in log₂(TPM + offset). Standardization was repeated at each offset. Outlines mark the primary offset of 1.",
      "f  Individual log-expression differences without standardization. The Kynu and Haao terms receive equal weights. Black ticks show medians. Axes differ between contrasts.")
    put(legends,"Legends_EN")
    method<-c("Supplementary Methods for Result 5",
      "Source data and experimental unit",
      "We obtained the processed TPM matrix, family SOFT records and series matrix for GSE205803 (Thomas et al., 2022). The authors exposed mouse microglia to 2.5 µM fluorescent Aβ42 for 2 h in vitro and sorted the cells by Aβ42 signal. We used age and fraction labels from GEO. The exposure protocol was present for all 16 libraries, although only eight records also listed exposure as a sample characteristic.",
      "The legend to the source study’s Figure 3 describes four replicates per group, each comprising material from three male mice, aged 2 or 18 months. The mouse counts in the sorting Methods are ambiguous. We did not infer a total animal count. We matched DH labels to GEO accessions and checked the BioSample and sequencing run records for PRJNA847625. Four runs mapped to each library. Neither the titles nor the run records provided a verified source-pool key shared by the two fractions.",
      "Orthology and score definition",
      "We retained the human genes that qualified for the all-state MIN20 analysis. Ensembl Compara and Mouse Genome Informatics identified one-to-one mouse orthologues of KYNU, HAAO, QPRT and NAMPT. We required a unique feature, finite nonnegative TPM in every library and nonzero variance. Kmo was outside the fixed human score. We used deposited TPM values without renormalization, imputation or count-based modeling.",
      "We standardized log₂(TPM + 1) for each gene using its mean and sample standard deviation across all 16 libraries. M3 was the average of the Kynu and Haao z scores, centered again and divided by its sample standard deviation. M4 and M1 were the Qprt and Nampt z scores. D34 and D14 subtract M4 from M3 and M1, respectively. Both contrasts contain the same subtracted Qprt score. We used mouse-specific scaling, so numerical scores are not directly comparable with human scores.",
      "Descriptive analysis and quality checks",
      paste0("We summarized each age-by-fraction group with all four observations, medians, ranges and linearly interpolated quartiles (R type 7). We repeated scoring at offsets of 0.1, 0.5 and 2 TPM and calculated unstandardized differences using the same gene weights. For PCA we excluded the four branch genes and retained ",fmtN(np)," unique, variable features with TPM ≥ 1 in at least four libraries. We centered log₂(TPM + 1) by feature without scaling. We calculated Pearson correlations between library profiles before centering. Average-linkage clustering on 1 − r set the display order in Fig. S5c,d. We inferred no sample relationships from this ordering. No library was removed based on PCA or gene expression."),
      "The planned family comprised an uptake comparison and an age-by-uptake interaction for each contrast. Neither source pairing nor independent sampling could be verified. We left all four tests unevaluated and did not calculate adjusted P values. Fluorescence after exposure cannot identify baseline uptake capacity, degradation, clearance or metabolic flux.")
    put(method,"Supplementary_Methods_EN")
    put(c("Thomas AL, Lehn MA, Janssen EM, Hildeman DA, Chougnet CA. Naturally-aged microglia exhibit phagocytic dysfunction accompanied by gene expression changes reflective of underlying neurologic disease. Sci Rep. 2022, 12, 19471. See Fig. 3 and the sorting Methods. https://doi.org/10.1038/s41598-022-21920-y",
      "NCBI Gene Expression Omnibus. GSE205803. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205803",
      "NCBI BioProject and linked sequencing records. https://www.ncbi.nlm.nih.gov/bioproject/PRJNA847625",
      "Ensembl Compara. Orthologue queries by symbol. https://rest.ensembl.org/documentation/info/homology_symbol",
      "Mouse Genome Informatics. Protein-coding orthologues. https://www.informatics.jax.org/downloads/reports/HOM_ProteinCoding.rpt"),"References_EN")
    # The offline viewer reuses the exact grid drawings. Select a library on either plate.
    make_svg<-function(supp){
      p<-file.path(fd,if(supp)"FigureS5_v3.3.svg" else "Figure5_v3.3.svg")
      (function(){
        grDevices::svg(p,width=W/72,height=478/72,bg="white",family="sans")
        on.exit(grDevices::dev.off())
        grid::grid.newpage();push(0,0,W,478);compose(supp);grid::popViewport()
      })()
      l<-readLines(p,warn=FALSE)
      l[which(startsWith(l,"<svg"))[1]:length(l)]
    }
    values<-cbind(sm$label,sm$group,q$spots,q$ge1,pcs[,1:2],v,sc,xd,xe(sc$D34),ye(sc$D14),row5,s0$Z,t(gmed[,sm$group]),x5a,y5a)
    rows<-vapply(1:16,function(i)paste0('["',sm$GSM[i],'",',paste(sprintf("%.12g",values[i,]),collapse=","),']'),character(1))
    html<-c(r"---(<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>GSE205803 | Library explorer</title>
<style>
*{box-sizing:border-box}body{font:15px/1.4 Arial,sans-serif;margin:0;background:#f2f6f8;color:#132b3c}
header,main{max-width:1430px;margin:auto;padding:14px 20px}
header,nav{display:flex;align-items:center;gap:10px;flex-wrap:wrap}header{justify-content:space-between}
header strong{font-size:19px}main{padding-top:0;display:grid;grid-template-columns:minmax(0,1fr) 310px;gap:16px;align-items:start}
#plot,aside{background:white;border:1px solid #dae5e9;border-radius:5px;padding:10px}
#plot svg{width:100%;height:auto;display:block}aside{padding:18px;position:sticky;top:12px}button,select{background:white;font:inherit;border:1px solid #bdcfd7;border-radius:4px;padding:7px 14px;color:#132b3c;cursor:pointer}
button[aria-pressed="true"]{background:#006e68;color:white;border-color:#006e68}
select{width:100%;margin-top:6px;font-weight:bold}p{font-size:14px;color:#405865}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}td{border-bottom:1px solid #e1e8ea;padding:4px 0}td:not(:first-child){text-align:right;font-weight:600}small{font-size:12px;color:#506477}h3{font-size:15px;color:#00766f;margin:12px 0 3px}#hit>*{cursor:pointer}#hit>*:hover{stroke:#00766f;stroke-width:.85}#hit .picked{stroke:#132b3c;stroke-width:1;fill:#00766f;fill-opacity:.07}
@media(max-width:820px){main{grid-template-columns:1fr;padding:5px}header{padding:10px}aside{position:static}}
</style>
<header><strong>GSE205803 · Mouse microglia</strong><nav><button id="main">Figure 5</button><button id="supp">Figure S5</button></nav></header>
<main><div id="plot"></div><aside><label for="pick">Library</label><select id="pick"></select><div id="detail" aria-live="polite"></div>
<p id="hint"></p><p>Four libraries per group. The public records do not identify the source pools. Scores use a common mouse scale.</p></aside></main>
<template id="t0">)---",make_svg(FALSE),'</template><template id="t1">',make_svg(TRUE),'</template><script>',
    paste0("const data=[",paste(rows,collapse=",\n"),"];"),
    r"---(
const el=s=>document.getElementById(s),pick=el('pick'),groups=['2 mo · Aβ42−','2 mo · Aβ42+','18 mo · Aβ42−','18 mo · Aβ42+'];
let which=0,current=0;
data.forEach((r,i)=>pick.add(new Option('DH'+r[1]+'b  /  '+groups[r[2]-1],i)));
function rankInGene(i,j){return 1+data.filter(a=>a[28+j]<data[i][28+j]).length}
function show(i){
 current=i;pick.value=String(i);let r=data[i];
 let t='<p>'+r[0]+' · DH'+r[1]+'b</p>';
 function section(name,labels,start,digits){
 t+='<h3>'+name+'</h3><table>'+labels.map((l,j)=>'<tr><td>'+l+'</td><td>'+r[start+j].toLocaleString('en-US',{minimumFractionDigits:digits,maximumFractionDigits:digits})+'</td></tr>').join('')+'</table>'}
 t+='<h3>Expression</h3><table><tr><td>Gene</td><td>TPM</td><td>Median¹</td><td>z</td><td>Rank</td></tr>';
 ['Kynu','Haao','Qprt','Nampt'].forEach((a,j)=>{t+='<tr><td><i>'+a+'</i></td><td>'+r[7+j].toFixed(3)+'</td><td>'+r[24+j].toFixed(2)+'</td><td>'+r[20+j].toFixed(2)+'</td><td>'+rankInGene(i,j)+'</td></tr>'});
 t+='</table><small>¹ TPM in this age and fraction. Rank 1 is the lowest expression among all 16 libraries.</small>';
 section('Branch scores and contrasts',['M3','M4','M1','D34','D14'],11,3);
 section('Library coverage',['Sequencing spots','Features ≥ 1 TPM'],3,0);
 section('Principal components',['PC1','PC2'],5,2);
 el('detail').innerHTML=t;
 document.querySelectorAll('#hit>*').forEach(x=>x.classList.toggle('picked',Number(x.dataset.i)===i))
}
function plate(k){
 which=k;el('main').setAttribute('aria-pressed',!k);el('supp').setAttribute('aria-pressed',!!k);
 el('plot').replaceChildren(el('t'+k).content.cloneNode(true));
 const svg=document.querySelector('#plot svg'),ns=svg.namespaceURI,h=document.createElementNS(ns,'g');h.id='hit';svg.append(h);
 el('hint').textContent=k?'Select a PCA point or a row in c or d.':'Select a numbered dot in a, a bar in b, a column in d or a point in e. The selection follows you across figures.';
 function add(i,name,attrs){let a=document.createElementNS(ns,name);a.dataset.i=i;a.setAttribute('fill','transparent');for(const [k,v] of Object.entries(attrs))a.setAttribute(k,v);
 let t=document.createElementNS(ns,'title');t.textContent='DH'+data[i][1]+'b';a.append(t);a.onclick=()=>show(i);h.append(a)}
 data.forEach((r,i)=>{let g=Math.floor(i/4);
 if(!k){
 for(let j=0;j<4;j++){
   add(i,'circle',{cx:6+r[28+j],cy:5+r[32+j],r:5.01,'data-gene':j});
   h.lastChild.firstChild.textContent='DH'+r[1]+'b · '+['Kynu','Haao','Qprt','Nampt'][j]+' · rank '+rankInGene(i,j)+'/16 · z = '+r[20+j].toFixed(2)
 }
 add(i,'rect',{x:6+r[16]-13.8,y:228.45,width:27.6,height:94.85});
 add(i,'rect',{x:265+g*61+6.22*(i%4),y:36.8,width:6,height:70});
 add(i,'circle',{cx:6+r[17],cy:339+r[18],r:4.03})}
 else{add(i,'rect',{x:52,y:164+r[19]-3.63,width:148,height:7.26});
 add(i,'rect',{x:247,y:164+r[19]-3.63,width:257,height:7.26});
 add(i,'circle',{cx:36+(r[5]+230)*202/500,cy:126-(r[6]+95)*82/212,r:4.2})}});
 show(current)
}
pick.onchange=()=>show(+pick.value);el('main').onclick=()=>plate(0);el('supp').onclick=()=>plate(1);plate(0);
</script></html>)---")
    writeLines(enc2utf8(html),file.path(share,"Figure5_Explore_v3.3.html"),useBytes=TRUE)
    writeLines(capture.output(sessionInfo()),file.path(share,"R_sessionInfo.txt"))
    writeLines("COMPLETE",file.path(out,"STATUS.txt"))
    note("COMPLETE | ",share)
    invisible(out)
 }
 invisible(run5())
})
