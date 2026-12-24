# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9 | Result 4 v3.2 | External cortical microglial branch contrasts
# source("E:/AD9/Result4_External_Cortex_v3.2.R",encoding="UTF-8")
# 已有 Stage 1.2 计数即可运行。默认校验 Result 2 v3.2 输出，未保留时用脚本内锁定的同一组参考值。
# 可设置 AD9_ROOT、AD9_EXT_RUN、AD9_R2_RUN。可选路径指向含 Share 的运行目录。
# R >= 4.2, edgeR, limma, grid, Cairo PNG/TIFF/PDF. Offline. No changes to existing files.
# Only aggregate files in Share. Local contains donor-level data. No GSE264648 disease effects queried.
# External effects had been inspected previously. The regional tests do not establish independent replication.
local({
  run4 <- function(){
    oo <- options(stringsAsFactors=FALSE,OutDec=".",digits=12)
    on.exit(options(oo),add=TRUE)
    check <- function(ok,...)if(!isTRUE(ok))stop(...,call.=FALSE)
    check(getRversion()>="4.2" && all(capabilities(c("cairo","png","tiff"))),"需要 R >=4.2 并支持 Cairo、PNG、TIFF。")
    for(pkg in c("edgeR","limma"))check(requireNamespace(pkg,quietly=TRUE),"缺少 ",pkg,"，请在匹配的 Bioconductor 环境中补齐。")
    root <- normalizePath(Sys.getenv("AD9_ROOT","E:/AD9"),winslash="/",mustWork=TRUE)
    parent <- file.path(root,"13_External_Microglia_Pseudobulk_v1.0")
    src <- Sys.getenv("AD9_EXT_RUN",file.path(parent,"20261219_001120_9708"))
    acc <- c("GSE148822","GSE160936")
    defs <- list(c("Main","Feature500_2500"),c("Main","C1_only","Expanded_C147","SourceQC_core"))
    regs <- list(c("OC","OTC","OTC_minus_OC"),c("SSC","EC","EC_minus_SSC"))
    reg <- unlist(regs); reg4 <- reg[c(1,2,4,5)]
    nms <- c("Donor_region_metadata","Raw_matrix_QC","Panel50_main","Panel50_sensitivity")
    countname <- function(a,k)paste0(a,"_",k,"_raw_counts.csv.gz")
    need <- c(file.path("Share",c("RUN_SUMMARY.txt",paste0(nms,".csv"))),
      unlist(lapply(1:2,function(i)countname(acc[i],defs[[i]]))))
    ready <- function(z)all(file.exists(file.path(z,need)))&&startsWith(readLines(file.path(z,need[1]),n=1,warn=FALSE),"COMPLETE")
    if(!ready(src)&&!nzchar(Sys.getenv("AD9_EXT_RUN"))){
      dirs <- list.dirs(parent,recursive=FALSE)
      dirs <- dirs[vapply(dirs,ready,logical(1))]
      coded <- file.path(root,"Result4_v3.2","Inputs_Stage12")
      if(!dir.exists(coded))coded <- file.path(root,"Result4_v3.1","Inputs_Stage12")
      if(!length(dirs) && !dir.exists(src) && ready(coded)){
        dirs <- coded
        message("使用包内重新编码的 Stage 1.2 输入。")
      }
      check(length(dirs)==1,"未找到唯一完整的 Stage 1.2 运行，请设置 AD9_EXT_RUN。")
      src <- dirs[1]
    }
    check(ready(src),"Stage 1.2 结果不全。请检查 ",src)
    out <- file.path(root,"17_Result4_External_Cortex_v3.2",paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
    if(dir.exists(out))out <- tempfile("run_",dirname(out))
    check(dir.create(out,recursive=TRUE),"无法建立输出目录。")
    share <- file.path(out,"Share");td <- file.path(share,"Tables");fd <- file.path(share,"Figures");priv <- file.path(out,"Local")
    for(z in c(td,file.path(fd,"Panels"),priv))dir.create(z,recursive=TRUE)
    note <- function(...){s<-paste0(format(Sys.time(),"%H:%M:%S")," | ",paste0(...,collapse=""));message(s);cat(s,"\n",file=file.path(out,"Run_log.txt"),append=TRUE)}
    writeLines("INCOMPLETE",file.path(out,"STATUS.txt"))
    csv <- function(f)read.csv(f,check.names=FALSE,fileEncoding="UTF-8-BOM",na.strings="NA",comment.char="")
    txt <- function(x,nm)writeLines(enc2utf8(x),file.path(share,paste0(nm,".txt")),useBytes=TRUE)
    put <- function(d,nm,path=td)write.csv(d,file.path(path,paste0(nm,".csv")),row.names=FALSE,fileEncoding="UTF-8",na="NA")
    bind <- function(x){d<-do.call(rbind,unname(x));rownames(d)<-NULL;d}
    near <- function(a,b,tol=1e-7)length(a)==length(b)&&all(is.na(a)==is.na(b))&&all(abs(a[!is.na(a)]-b[!is.na(b)])<tol)
    adj <- function(p,n,m="BH"){ok<-is.finite(p);v<-rep(NA_real_,length(p));if(any(ok))v[ok]<-p.adjust(p[ok],m,n=n);v}
    note("Inputs | ",src)
    put(data.frame(input=need,MD5=unname(tools::md5sum(file.path(src,need)))),"00_Input_checksums")
    readExt <- function(k)csv(file.path(src,"Share",paste0(k,".csv")))
    md<-readExt(nms[1]);qc<-readExt(nms[2]);old<-readExt(nms[3]);alt<-readExt(nms[4])
    check(nrow(md)==60L&&!anyDuplicated(md$GSM)&&nrow(old)==300L&&nrow(alt)==900L,"Stage 1.2 表不匹配。")
    oldall<-rbind(old,alt)
    panel<-unique(old$gene); ge<-c("KYNU","HAAO","QPRT","NAMPT"); ds<-c("D34","D14")
    check(length(panel)==50 && all(ge%in%panel),"50 基因面板不匹配。")
    # Frozen aggregate parameters from the original Result 2 v3.2 output, never estimated from an external disease group.
    ref <- read.csv(text="reference,n_nonAD,variable,center,sd
MIN20,194,KYNU,7.55833017026617,0.544294293998872
MIN20,194,HAAO,5.02376787677389,0.823892968046955
MIN20,194,QPRT,4.29915684627928,0.825200792041622
MIN20,194,NAMPT,6.26801338413891,1.85147857522182
MIN20,194,Mean_z_KYNU_HAAO,-1.44205595345763e-16,0.694016968907817")
    anchor <- read.csv(text="term,n,beta,lo,hi,p,q
D34,378,-0.211686212585756,-0.618663090715484,0.195290665543972,0.307036424490048,1
D14,378,-0.0325505959765777,-0.496088533449731,0.430987341496576,0.890239334366823,1")
    rp<-file.path(root,"15_Result2_Sun_PFC_v3.2")
    r2<-Sys.getenv("AD9_R2_RUN","")
    if(!nzchar(r2)&&dir.exists(rp)){
      ok<-function(d)file.exists(file.path(d,"STATUS.txt"))&&identical(readLines(file.path(d,"STATUS.txt"),n=1,warn=FALSE),"COMPLETE")
      rr<-sort(list.dirs(rp,recursive=FALSE),decreasing=TRUE);rr<-rr[vapply(rr,ok,logical(1))]
      if(length(rr))r2<-rr[1]
    }
    if(nzchar(r2)){
      note("Verify locked MIN20 scale | ",r2)
      read2<-function(z)csv(file.path(r2,"Share","Tables",paste0(z,".csv")))
      hh<-subset(read2("Reference_parameters"),reference=="MIN20");hh<-hh[match(ref$variable,hh$variable),]
      co<-read2("01_Core4");mm<-subset(read2("R1_branch_membership"),min_nuclei==20 & scope=="All")
      check(near(hh$center,ref$center,1e-9)&&near(hh$sd,ref$sd,1e-9)&&all(hh$n_nonAD==194)&&
        identical(mm$locked_all20[match(c("M3","M4","M1"),mm$branch)],c("KYNU|HAAO","QPRT","NAMPT"))&&
        all(is.na(co$beta[match(c("I34","I14"),co$term)])),"R2 成员或标尺与既定版本不符。")
      for(k in names(anchor)[-1])check(near(co[[k]][match(ds,co$term)],anchor[[k]],1e-8),"R2 效应不一致。")
    }else note("R2 run not found. Using the embedded, locked R2 v3.2 aggregate reference.")
    put(ref,"01_Sun_reference");put(anchor,"02_Sun_context")
    score <- function(E,mode="Sun",controls=NULL){
      E<-E[,ge,drop=FALSE]
      if(mode=="Raw"){Z<-E;m3<-rowMeans(Z[,1:2])}else{
        mu <- ref$center[1:4]; sg <- ref$sd[1:4]
        if(mode=="Local"){mu<-colMeans(E[controls,]);sg<-apply(E[controls,],2,sd)}
        check(all(sg>0),"Zero reference SD")
        Z<-sweep(sweep(E,2,mu,"-"),2,sg,"/")
        z3<-rowMeans(Z[,1:2])
        m3<-if(mode=="Local")(z3-mean(z3[controls]))/sd(z3[controls]) else (z3-ref$center[5])/ref$sd[5]
      }
      z<-cbind(M3=m3,M4=Z[,"QPRT"],M1=Z[,"NAMPT"])
      cbind(z,D34=z[,1]-z[,2],D14=z[,3]-z[,2])
    }
    # Fit contrasts as donor outcomes. Covariance between components is retained.
    hc <- function(X,Y){
      q<-qr(X);df<-nrow(X)-ncol(X);check(q$rank==ncol(X)&&df>0,"Model rank")
      H<-solve(crossprod(X),t(X));lev<-rowSums(X*t(H));check(max(lev)<.9999999,"Saturated design")
      b<-H%*%Y;U<-(Y-X%*%b)/(1-lev)
      se<-sqrt(colSums((U*H[2,])^2));est<-as.numeric(b[2,]);u<-qt(.975,df)*se
      data.frame(term=colnames(Y),beta=est,se=se,lo=est-u,hi=est+u,p=2*pt(-abs(est/se),df),df=df,max_hat=max(lev),row.names=NULL)
    }
    storeFits<-storeGate<-storePanel<-storePair<-storeQC<-storeMeta<-storeLOO<-storePerm<-storeScore<-storeNorm<-list()
    for(ic in 1:2)for(def in defs[[ic]]){
      a<-acc[ic];lab<-paste(a,def);rr<-regs[[ic]];note("TMM and donor-level models | ",lab)
      f<-read.csv(gzfile(file.path(src,countname(a,def))),check.names=FALSE,na.strings="NA",comment.char="",quote="\"")
      meta<-md[md$accession==a,];qq<-qc[qc$accession==a & qc$definition==def,]
      check(!anyDuplicated(f$feature_id)&&!anyDuplicated(qq$GSM)&&setequal(qq$GSM,meta$GSM)&&setequal(colnames(f)[-(1:2)],meta$GSM),"Invalid keys")
      qq<-qq[match(meta$GSM,qq$GSM),];Y<-as.matrix(f[,meta$GSM]);rownames(Y)<-f$feature_id
      check(all(is.finite(Y))&&all(Y>=0 & Y==round(Y))&&all(colSums(Y)==qq$UMI)&&all(colSums(Y>0)==qq$genes_nonzero)&&all(qq$nuclei>=20),"Counts disagree with source QC")
      meta$nuclei<-qq$nuclei
      ctl<-if(ic==1)"CTR" else "Non-disease control"
      m<-meta[meta$pathology_group%in%c(ctl,"AD"),]
      i<-which(m$region_code==rr[1]);j<-which(m$region_code==rr[2])
      check(setequal(m$donor_id[i],m$donor_id[j])&&!anyDuplicated(m$donor_id[i])&&!anyDuplicated(m$donor_id[j]),"Incomplete pairs")
      j<-j[match(m$donor_id[i],m$donor_id[j])]
      for(x in c("age","sex","pathology_group","donor_id"))check(all(m[i,x]==m[j,x]),"Pair mismatch")
      d<-m[i,];ad<-as.integer(d$pathology_group=="AD");age<-d$age-mean(d$age);sex<-factor(d$sex)
      N<-nrow(d);n1<-sum(ad);n0<-N-n1
      check(N==c(15,12)[ic] && n1==c(10,6)[ic] && nrow(meta)-nrow(m)==c(6,0)[ic],"Unexpected cohort size")
      storeQC[[lab]]<-data.frame(accession=a,definition=def,features=nrow(Y),samples=ncol(Y),model_samples=nrow(m),n_AD=n1,n_control=n0,
          all_nuclei=sum(meta$nuclei),model_nuclei=sum(m$nuclei),min_per_sample=min(m$nuclei),max_per_sample=max(m$nuclei))
      y<-edgeR::calcNormFactors(edgeR::DGEList(counts=Y[,m$GSM]),method="TMM")
      C<-edgeR::cpm(y);L<-edgeR::cpm(y,log=TRUE,prior.count=2)
      storeNorm[[lab]]<-data.frame(accession=a,definition=def,GSM=m$GSM,lib_size=y$samples$lib.size,TMM=y$samples$norm.factors)
      ix<-match(panel,f$symbol);ix[tabulate(match(f$symbol,panel),nbins=50)!=1]<-NA
      ids<-ix[match(ge,panel)];check(!anyNA(ids),"Nonunique locked member")
      E<-t(L[ids,,drop=FALSE]);colnames(E)<-ge
      S<-score(E);R<-score(E,"Raw");J<-score(E,"Local",m$pathology_group==ctl)
      storeScore[[lab]]<-data.frame(m[c("accession","GSM","donor_id","region_code","pathology_group","age","sex","nuclei")],definition=def,E,S)
      ok<-lapply(list(i,j),function(ii)rowSums(C[,ii,drop=FALSE]>=1)>=3)
      for(h in 1:2){
        ii<-list(i,j)[[h]]; eff<-y$samples$lib.size[ii]*y$samples$norm.factors[ii]
        ff<-edgeR::filterByExpr(y$counts[ids,ii],group=ad,lib.size=eff)
        storeGate[[paste(lab,h)]]<-data.frame(accession=a,definition=def,region=rr[h],gene=ge,n=N,positive=rowSums(C[ids,ii]>0),
            n_cpm1=rowSums(C[ids,ii]>=1),base=ok[[h]][ids]&apply(E[ii,],2,var)>0,filterByExpr=as.logical(ff),filter_CPM=1e7/median(eff),required=n0)
      }
      if(def=="Main"){
        storeMeta[[a]]<-bind(lapply(0:1,function(v){
          k<-which(ad==v);data.frame(accession=a,group=c("Control","AD")[v+1],donors=length(k),female=sum(toupper(substr(d$sex[k],1,1))=="F"),
          age_min=min(d$age[k]),age_median=median(d$age[k]),age_max=max(d$age[k]),region1=rr[1],region2=rr[2],
          nuclei1=sum(m$nuclei[i[k]]),nuclei2=sum(m$nuclei[j[k]]))
        }))
        alloc<-combn(N,n1);B<-ncol(alloc);P<-matrix(-1/n0,N,B);P[cbind(as.vector(alloc),rep(seq_len(B),each=n1))]<-1/n1
      }
      for(h in 1:3){
        key<-paste(lab,h);r<-rr[h];ii<-if(h==1)i else j
        diffpair<-function(A)if(h==3)A[j,,drop=FALSE]-A[i,,drop=FALSE] else A[ii,,drop=FALSE]
        G<-diffpair(t(L));ab<-if(h==3)rowMeans(L) else colMeans(G)
        eligible<-list(ok[[1]],ok[[2]],ok[[1]]&ok[[2]])[[h]] & is.finite(ab)&apply(G,2,var)>0
        check(all(eligible[ids]),"A locked gene is ineligible. Review before interpreting any branch effect.")
        X<-model.matrix(~ad);X2<-model.matrix(~ad+age+sex)
        for(model in if(def=="Main")c("MAIN","AGE_SEX") else "CELL_DEFINITION"){
          xx<-if(model=="AGE_SEX")X2 else X
          # Refit the archived limma-trend screens using all eligible features for moderation.
          fit<-limma::eBayes(limma::lmFit(t(G[,eligible,drop=FALSE]),xx),trend=ab[eligible])
          k<-match(ix,which(eligible));b<-fit$coefficients[k,2];ss<-fit$stdev.unscaled[k,2]*sqrt(fit$s2.post[k])
          ci0<-qt(.975,df=fit$df.total[k])*ss
          storePanel[[paste(key,model)]]<-data.frame(accession=a,definition=def,contrast=r,family=model,gene=panel,
             status=ifelse(is.na(ix),"AMBIGUOUS",ifelse(is.na(k),"LOW_CPM_OR_INVARIANT","TESTED")),
             beta=b,se=ss,lo=b-ci0,hi=b+ci0,p=fit$p.value[k,2],row.names=NULL)
        }
        U<-diffpair(S)
        designs<-if(def=="Main")c("Primary","Age_sex","Raw_logCPM","Local_control") else def
        for(hh in designs){
          val<-switch(hh,Raw_logCPM=diffpair(R),Local_control=diffpair(J),U)
          z<-hc(if(hh=="Age_sex")X2 else X,val)
          check(near(z$beta[4:5],z$beta[c(1,3)]-z$beta[2]),"Component identity")
          storeFits[[paste(key,hh)]]<-data.frame(accession=a,definition=def,comparison=r,kind=if(h<3)"Region" else "Paired_difference",model=hh,n_AD=n1,n_control=n0,z)
        }
        if(def=="Main"){
          vals<-U[,ds,drop=FALSE]
          beta<-hc(X,vals)$beta
          loo<-t(vapply(1:N,function(t)hc(X[-t,,drop=FALSE],vals[-t,,drop=FALSE])$beta,numeric(2)))
          storeLOO[[key]]<-data.frame(accession=a,comparison=r,omitted=d$donor_id,group=ifelse(ad,"AD","Control"),D34=loo[,1],D14=loo[,2])
          perms<-t(P)%*%vals
          storePerm[[key]]<-data.frame(accession=a,comparison=r,allocation=seq_len(B),D34=perms[,1],D14=perms[,2])
          storePair[[key]]<-data.frame(accession=a,comparison=r,term=ds,allocations=B,
            fraction_extreme=colMeans(sweep(abs(perms),2,abs(beta)-1e-10,">=")),loo_min=apply(loo,2,min),loo_max=apply(loo,2,max),
            same_sign=colSums(sweep(loo,2,beta,"*")>0),deletions=N)
        }
      }
    }
    sc<-bind(storeScore);gate<-bind(storeGate);details<-bind(storeFits);pr<-bind(storePanel)
    loo<-bind(storeLOO);perms<-bind(storePerm);xx<-bind(storePair);QC<-bind(storeQC);dem<-bind(storeMeta)
    put(sc,"Donor_scores",priv);put(loo,"Deletion_estimates",priv);put(perms,"Allocations",priv);put(bind(storeNorm),"Normalization",priv)
    put(QC,"03_Matrix_QC");put(dem,"04_Donors");put(gate,"05_Expression_gates")
    idP<-function(z)with(z,paste(accession,definition,contrast,family,gene))
    check(!anyDuplicated(idP(pr))&&setequal(idP(pr),idP(oldall)),"Panel family mismatch")
    pr<-pr[match(idP(oldall),idP(pr)),]
    pr$q_contrast<-pr$q_family<-NA_real_
    for(g in split(seq_len(nrow(pr)),pr$family))pr$q_family[g]<-adj(pr$p[g],length(g))
    for(g in split(seq_len(nrow(pr)),with(pr,paste(family,contrast,definition))))pr$q_contrast[g]<-adj(pr$p[g],50L)
    check(all(pr$status==oldall$status)&&near(pr$beta,oldall$log2_effect),"Earlier gene coefficients do not agree")
    errs<-data.frame(measure=c("beta","SE","lo","hi","p","q_contrast","q_family"),
      max_abs_difference=vapply(seq_len(7),function(i){
        absdiff<-abs(pr[[c("beta","se","lo","hi","p","q_contrast","q_family")[i]]]-oldall[[c("log2_effect","SE","lower95","upper95","p","q_contrast","q_family")[i]]])
        max(absdiff,na.rm=TRUE)
      },numeric(1)))
    put(errs,"06_Computation_check")
    note("Largest difference from archived models | ",max(errs$max_abs_difference))
    check(max(errs$max_abs_difference)<.0001,"Original single-gene fits diverged. Inspect 06_Computation_check.")
    pr$annotation_marker<-oldall$annotation_marker
    pm<-subset(pr,family=="MAIN")
    check(nrow(pm)==300L&&sum(is.finite(pm$p))==280L&&sum(pm$p<.05,na.rm=TRUE)==20&&sum(pm$q_family<.05,na.rm=TRUE)==0,"Main screen mismatch")
    put(pm,"07_Panel50_main");put(subset(pr,family!="MAIN"),"08_Panel50_sensitivities")
    pp<-subset(details,model=="Primary"&term%in%ds);row.names(pp)<-NULL
    check(nrow(pp)==12&&all(is.finite(pp$beta)),"Unexpected external family")
    pp$q12<-adj(pp$p,12);pp$holm12<-adj(pp$p,12,"holm");pp$BY12<-adj(pp$p,12,"BY")
    pp$Sun_sign_match<-ifelse(pp$kind=="Region",sign(pp$beta)==sign(anchor$beta[match(pp$term,ds)]),NA)
    pp$interval_includes_zero<-pp$lo<=0 & pp$hi>=0
    check(all(pp$comparison==xx$comparison&pp$term==xx$term),"Resampling order")
    pp<-cbind(pp,xx[,4:9])
    print(pp[,c("comparison","term","beta","lo","hi","p","q12","fraction_extreme","loo_min","loo_max")],digits=4)
    comp<-subset(details,model=="Primary"&!term%in%ds)
    comp$q18<-adj(comp$p,18)
    sens<-subset(details,model!="Primary"&term%in%ds)
    sens$family<-ifelse(sens$definition=="Main",sens$model,"Cell_definition")
    sens$q_sensitivity<-NA_real_
    for(g in split(seq_len(nrow(sens)),sens$family))sens$q_sensitivity[g]<-adj(sens$p[g],length(g))
    put(pp,"09_External_contrasts");put(comp,"10_Branch_components");put(sens,"11_Sensitivity");put(details,"12_Models_full")
    sm<-bind(lapply(reg,function(k){
      w<-pm[pm$contrast==k,]
      data.frame(comparison=k,planned=nrow(w),eligible=sum(is.finite(w$p)),nominal=sum(w$p<.05,na.rm=TRUE),
       within50=sum(w$q_contrast<.05,na.rm=TRUE),global300=sum(w$q_family<.05,na.rm=TRUE),smallest_p=min(w$p,na.rm=TRUE),smallest_global_q=min(w$q_family,na.rm=TRUE))
    }))
    put(sm,"13_Screen_summary")
    # Verify each regional effect difference algebraically. Within-donor covariance is retained in its own fit.
    for(ii in 1:2)for(k in ds){
      z<-pp[pp$accession==acc[ii]&pp$term==k,]
      check(near(z$beta[2]-z$beta[1],z$beta[3]),"Delta consistency")
    }
    Q<-subset(QC,definition=="Main")
    check(sum(Q$model_samples)==54&&sum(Q$model_nuclei)==160900,"Sample/nuclei total")
    put(data.frame(level=c("Matched replication","Cross-region context","Not assessable","Not assessable"),
      source=c("None",paste(acc,collapse=" and "),"Both external cohorts","GSE264648"),
      target=c("PFC lateAD vs nonAD","AD vs study control in all reconstructed microglia","MG2 vs MG0 interactions","Independent replication"),
      decision=c("No matched held-out cohort","Regional D34 and D14 estimated, prior disease effects reviewed","No matched state mapping and Sun interactions unavailable","Independence unresolved, excluded before expression analysis")),"14_Evidence")
    # Frozen Stage 1.2 screen above. This secondary criterion is shown without changing the main eligibility.
    ff<-subset(gate,definition=="Main")
    elig<-bind(lapply(1:6,function(i)bind(lapply(ds,function(k){
       tg<-if(k=="D34")ge[1:3] else ge[3:4]
       use<-if(reg[i]%in%reg4)reg[i] else regs[[(i-1)%/%3+1]][1:2]
       z<-ff[ff$region%in%use & ff$gene%in%tg,]
       data.frame(comparison=reg[i],term=k,stage12=all(z$base),passes_strict=all(z$filterByExpr),
          excluded=paste(with(z[!z$filterByExpr,],if(nrow(z[!z$filterByExpr,]))paste(region,gene) else ""),collapse=" | "))
    }))))
    put(elig,"15_Secondary_filter")
    sc0<-subset(sc,definition=="Main")
    visit<-bind(lapply(reg4,function(k)bind(lapply(c("Control","AD"),function(cc){
      x<-subset(sc0,region_code==k & (pathology_group=="AD")==(cc=="AD"))
      bind(lapply(c("M3","M4","M1",ds),function(t)data.frame(region=k,group=cc,term=t,n=nrow(x),average=mean(x[[t]]),sd=sd(x[[t]]),median=median(x[[t]]))))
    }))))
    put(visit,"16_Regional_scores")
    # Fancy et al., Acta Neuropathol. 147, 78 (2024), doi:10.1007/s00401-024-02727-9.
    # Supplementary data S2, rows 3:51, EC and SSC only, internal group numbers in first-occurrence order.
    # Specimen provenance screen only. No external gene expression or direct donor identifiers here.
    published <- read.csv(text="unit,region,amyloid,ptau,RIN
1,SSC,0.29,0.005,6.3
1,EC,0.332,0.01,6
2,SSC,0.325,0.031,6.7
2,EC,0.544,0.037,6.8
3,EC,0.408,0.036,7.7
4,EC,0.454,0.458,4.1
5,EC,0.514,0.039,3.4
3,SSC,0.343,0.037,7.9
6,EC,0.822,0.862,6.6
7,EC,0.393,0.523,7.8
4,SSC,0.227,0.041,5.3
8,EC,0.159,0.018,3.9
9,EC,0.066,0.247,8.2
5,SSC,0.375,0.031,2.7
10,EC,0.186,0.074,6.4
6,SSC,0.227,0.063,7.9
11,EC,0.987,0.122,6.9
12,EC,0.371,0.78,6
7,SSC,0.529,0.01,7.1
8,SSC,0.584,0.047,3.7
11,SSC,0.718,0.052,6.8
13,EC,1.764,1.884,6.6
14,EC,1.196,5.148,3.3
9,SSC,0.33,0.014,8.1
15,EC,0.822,2.597,7.7
10,SSC,0.531,0.041,4.5
12,SSC,1.53,0.177,6.9
16,EC,1.948,3.79,6.8
15,SSC,0.358,0.081,7.6
13,SSC,2.585,1.556,7.1
17,EC,1.986,2.439,2.6
14,SSC,2.214,1.907,6.2
16,SSC,3.654,1.709,7.7
17,SSC,2.9,4.526,3.3")
    from<-md[md$accession=="GSE160936",]
    overlap<-bind(lapply(0:1,function(h){
      fp<-function(r,a,b,q)paste(r,sprintf("%.3f",a),sprintf("%.3f",b),if(h)sprintf("%.1f",q) else "")
      o<-with(from,fp(region_code,amyloid_stained_area_percent,pTau_positive_cells_percent,RIN))
      v<-with(published,fp(region,amyloid,ptau,RIN))
      ok<-vapply(o,function(z)sum(v==z)==1L,logical(1))
      matchcode<-published$unit[match(o,v)];matchcode[!ok]<-NA
      pairs<-vapply(split(matchcode,from$donor_id),function(y)if(length(y)==2 && !anyNA(y)&&y[1]==y[2])y[1] else NA_integer_,integer(1))
      check(!anyDuplicated(na.omit(pairs)),"Duplicate matched pair")
      data.frame(rule=c("Region + amyloid + pTau","Region + amyloid + pTau + RIN")[h+1],
       matched_samples=sum(ok),samples=length(o),concordant_pairs=sum(!is.na(pairs)),pairs=length(pairs),
       status="Potential overlap, no shared donor key verified")
    }))
    check(all(overlap$matched_samples==c(21,20))&&all(overlap$concordant_pairs==c(10,9)),"Source metadata for overlap screen changed.")
    put(overlap,"17_Provenance_check")
    # ---- Figure 4 / Figure S4. All graphical elements are drawn from model output. ----
    W <- 510; fac <- 1
    ink <- "#132B3C"; subtle <- "#3F515D"; muted <- "#6A8190"; hair <- "#D2DEE3"
    teal <- "#00766F"; navy <- "#265D99"; rust <- "#BC5023"; purple <- "#774D86"
    wht <- "#FFFFFF"; gray <- "#F1F5F7"
    gcols <- c(Control=navy,AD=rust)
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
    ax <- "#90A3AE"; dark <- "#193048"; light <- "#E1E9EF"
    pos <- "#C35725";neg <- "#275E9F"; gl <- c("NAMPT","KYNU","HAAO","QPRT")
    # AD9 v3.2 figure specifications, dimensions in 1/72 inch, axes in data units.
    namesShort<-c("OC","OTC","OTC−OC","SSC","EC","EC−SSC")
    gg<-c("Control","AD")
    pairedY<-function(ic,k){
      h<-sc0[sc0$accession==acc[ic],];z<-h[h$region_code==regs[[ic]][1],];w<-h[h$region_code==regs[[ic]][2],]
      w<-w[match(z$donor_id,w$donor_id),]
      check(all(z$donor_id==w$donor_id),"Plot pairs")
      data.frame(group=ifelse(z$pathology_group=="AD","AD","Control"),age=z$age,female=toupper(substr(z$sex,1,1))=="F",
       r1=z[[k]],r2=w[[k]],delta=w[[k]]-z[[k]])
    }
    bar<-function(x,y,w,col=hair)ln(x,y,x+w,y,col,.68)
    bullet<-function(x,y,s,col,sz=6.1){dot(x,y,1.85,col);tx(x+4,y,s,sz,ink)}
    tic<-function(x,y,s)mid(x,y,s,5.8,subtle)
    lightgray<-"#F3F7F8"; thin<-"#DDE6E9"
    mainStats<-function(k)pp[pp$term==k,]
    rgbadapt<-function(cc,pr)grDevices::adjustcolor(cc,alpha.f=pr)
    positions<-function(y,step=3.0,sep=3.8){
      dx<-y*0
      for(i in seq_along(y)){
        z<-c(0,as.vector(rbind(1:12,-(1:12))))*step
        j<-which(abs(y[seq_len(i-1)]-y[i])<sep)
        if(!length(j))next
        good<-vapply(z,function(xx)all((dx[j]-xx)^2+(y[j]-y[i])^2>=sep^2),logical(1))
        dx[i]<-z[which(good)[1]]
      }
      dx
    }
    region_colors<-c("#226299","#C15326","#00766F","#774D86")
    # Figure 4 v3.2. Reuse all fixed contrasts, scores, label allocations and limma fits.
    ringOrder <- c("M3","M4","M1","D34","D14")
    ringColors <- ramp(c("#233E78","#497DB8","#9EC6DA","#F5F6F3","#F4BD88","#D57131","#902F25"))
    signedColor <- function(v,R)ringColors[round(pmax(-1,pmin(1,v/R))*80)+81]
    ringData <- lapply(1:2,function(ic){
      n<-pairedY(ic,"nuclei")
      mat<-sapply(ringOrder,function(k)pairedY(ic,k)$delta)
      check(near(mat[,1]-mat[,2],mat[,4]) && near(mat[,3]-mat[,2],mat[,5]),"Pair subtraction check")
      ord<-order(match(n$group,gg),n$r1+n$r2)
      data.frame(group=n$group[ord],mat[ord,],row.names=NULL)
    })
    sector <- function(x,y,inner,outer,start,end,fill){
      a<-seq(start,end,length.out=max(4,ceiling((end-start)*.65)))*pi/180
      poly(x+c(outer*sin(a),inner*sin(rev(a))),y-c(outer*cos(a),inner*cos(rev(a))),fill)
    }
    p4a<-function(){
      headp("a","Within-donor branch profiles")
      rt(275,4,"54 samples  ·  160,900 nuclei",6.3,subtle)
      mid(137,16,"One sector per donor    ·    Rings show paired regional differences",6.3,subtle)
      for(ic in 1:2){
        a<-ringData[[ic]];cx<-c(67,208)[ic];cy<-88.5
        n1<-sum(a$group==gg[1]);N<-nrow(a)
        width<-(360-41-3)/N
        start<-20.5+width*(seq_len(N)-1)+ifelse(a$group==gg[2],3,0)
        b0<-c(20,26.7,33.4,41.3,48)
        for(i in 1:N){
          for(j in seq_len(5)){
            sector(cx,cy,b0[j],b0[j]+6.22,start[i]+.32,start[i]+width-.32,
                   signedColor(a[i,ringOrder[j]],2.5))
          }
          sector(cx,cy,55.6,58.8,start[i]+.20,start[i]+width-.20,gcols[a$group[i]])
        }
        for(j in 1:5)mid(cx,cy-b0[j]-3.1,ringOrder[j],5.65,if(j<4)ink else dcols[ringOrder[j]],"bold")
        mid(cx,cy-4,c("OTC − OC","EC − SSC")[ic],6.5,ink,"bold")
        mid(cx,cy+5,paste(N,"donors"),6.0,subtle)
        mid(cx,27,acc[ic],6.95,ink,"bold")
        dot(cx+35,37,2,navy);tx(cx+39,37,paste("Ctrl",n1),6.25,navy,"bold")
        dot(cx-58,37,2,rust);tx(cx-54,37,paste("AD",N-n1),6.25,rust,"bold")
      }
      tx(0,155,"Paired difference",6.28,subtle)
      rt(66,155,"−2.5",6.05,ink)
      stripe(70,155,119,5,ringColors)
      ln(129.5,151.6,129.5,157.9,ink,.63);mid(129.5,163,"0",5.7)
      tx(193,155,"+2.5",6.05);rt(275,155,"Rim = diagnosis",6.05,subtle)
    }
    p4b<-function(){
      headp("b","Paired scores by region")
      bullet(8,16,"Control",navy,6.25);bullet(54,16,"AD",rust,6.25)
      ln(84,16,98,16,muted,.62);tx(102,16,"Donor",6.1,subtle)
      ln(136,16,150,16,ink,2);dot(143,16,2.15,wht,ink,1);tx(155,16,"Group mean",6.1,subtle)
      for(ic in 1:2){
        x0<-c(40,139)[ic];x1<-x0+56
        mid((x0+x1)/2,28,acc[ic],6.9,ink,"bold")
        for(j in 1:2){
          id<-ds[j];v<-pairedY(ic,id);y0<-c(64.5,132.5)[j]
          transformY<-if(j==1)function(z)y0-12*z else function(z)y0-7.12*z
          ticks<-if(j==1)-1:2 else seq(-2,4,by=2)
          if(ic==1)tx(4,c(55,124)[j],id,6.9,dcols[id],"bold","centre",90)
          for(t in ticks){
            y<-transformY(t);ln(x0-7,y,x1+7,y,if(t==0)ax else thin,.64,if(t==0)2 else 1)
            rt(x0-11,y,znum(t,0),5.85,subtle)
          }
          # Diagnosis groups have slight horizontal offsets. All vertical coordinates are unchanged.
          for(g in 1:2){
            u<-v[v$group==gg[g],];co<-gcols[g];dx<-c(-2.6,2.6)[g]
            yL<-transformY(u$r1);yR<-transformY(u$r2)
            ln(x0+dx,yL,x1+dx,yR,alpha(co,.42),.72)
            dot(x0+dx,yL,1.28,alpha(co,.72),wht,.22)
            dot(x1+dx,yR,1.28,alpha(co,.72),wht,.22)
          }
          for(g in 1:2){
            u<-v[v$group==gg[g],];co<-gcols[g];dx<-c(-2.6,2.6)[g]
            m<-transformY(c(mean(u$r1),mean(u$r2)))
            ln(x0+dx,m[1],x1+dx,m[2],wht,3.35)
            ln(x0+dx,m[1],x1+dx,m[2],co,2.2)
            dot(c(x0,x1)+dx,m,2.2,wht,co,1.36)
          }
          mid(x0,c(85,156)[j],regs[[ic]][1],6.35,ink,"bold")
          mid(x1,c(85,156)[j],regs[[ic]][2],6.35,ink,"bold")
        }
      }
    }
    # Rows are aligned across the component matrix and the contrast distributions.
    matY<-c(43,58,73,91.5,106.5,121.5)
    p4c<-function(){
      headp("c","Branch effects")
      tx(0,16,"AD minus control",6.12,subtle)
      rt(87,16,"−0.75",5.68);stripe(90,16,44,4.6,ringColors);tx(137,16,"+0.75",5.68)
      x<-c(58,97,136)
      for(j in 1:3){
        mid(x[j],24,c("M3","M4","M1")[j],6.35,ink,"bold")
        mid(x[j],31,c("KYNU, HAAO","QPRT","NAMPT")[j],5.6,subtle,"italic")
      }
      for(i in 1:6){
        v<-subset(comp,comparison==reg[i]);b<-v$beta[match(c("M3","M4","M1"),v$term)]
        y<-matY[i]
        tx(0,y,namesShort[i],6.4,ink,if(i%%3==0)"bold" else "plain")
        box(x,y,38.24,14.2,signedColor(b,.75))
        for(j in 1:3)mid(x[j],y,signedN(b[j]),6.7,if(abs(b[j])>.43)wht else ink,"bold")
      }
      mid(77,137.2,"Reference scale from the nonAD PFC",6.1,subtle)
    }
    # HC3 t intervals, all based on the same point estimates and SEs as v3.1.
    CI4 <- pp[c("accession","comparison","term","beta","se","df","p","q12")]
    for(lev in c(50,80,95)){
      radius<-qt(.5+lev/200,CI4$df)*CI4$se
      CI4[[paste0("lo",lev)]]<-CI4$beta-radius
      CI4[[paste0("hi",lev)]]<-CI4$beta+radius
    }
    check(near(CI4$lo95,pp$lo)&&near(CI4$hi95,pp$hi),"CI source mismatch")
    p4d<-function(){
      headp("d","Branch contrasts and uncertainty")
      rt(330,4,"AD minus control",6.3,subtle)
      tx(0,16,"Pointwise CI",6.18,subtle)
      for(i in 1:3){
        x<-49+(i-1)*33
        box(x,16,11,6.0,alpha(ink,c(.83,.48,.19)[i]));tx(x+8,16,c("50%","80%","95%")[i],6.05)
      }
      rt(330,16,"BH correction across 12 tests",6.15,subtle)
      for(i in 1:6){
        y<-matY[i]
        if(i%%3==0)box(165,y,330,14.6,"#EFF4F6")
        tx(0,y,namesShort[i],6.25,ink,if(i%%3==0)"bold" else "plain")
      }
      for(j in 1:2){
        z<-CI4[CI4$term==ds[j],];co<-dcols[j]
        off<-c(34,185)[j];xp<-function(v)off+44+v*17
        mid(xp(0),28,c("D34    M3 − M4","D14    M1 − M4")[j],6.7,co,"bold")
        mid(off+102,28,"β",6.65,ink,"bold");mid(off+129,28,"BH q",6.16,subtle,"bold")
        for(x in c(-2,0,2)){
          ln(xp(x),35,xp(x),129,if(x==0)muted else hair,if(x==0).75 else .49,if(x==0)2 else 1)
          mid(xp(x),137.2,znum(x,0),5.9,subtle)
        }
        for(i in 1:6){
          y<-matY[i];b<-z$beta[i]
          l<-xp(z$lo95[i]);h<-xp(z$hi95[i])
          # Nested bands are separately colored; opacity is not additive.
          for(k in 1:3){
            lo<-xp(z[[c("lo95","lo80","lo50")[k]]][i]);hi<-xp(z[[c("hi95","hi80","hi50")[k]]][i])
            box((lo+hi)/2,y,hi-lo,7.9,wht)
            box((lo+hi)/2,y,hi-lo,7.9,alpha(co,c(.19,.48,.83)[k]))
          }
          ln(l,y-3.95,l,y+3.95,co,.68);ln(h,y-3.95,h,y+3.95,co,.68)
          ln(xp(0),y-3.98,xp(0),y+3.98,alpha(ink,.63),.58,2)
          if(i%%3==0)diamond(xp(b),y,3.25,wht,co,.92) else dot(xp(b),y,2.25,wht,co,.92)
          mid(off+102,y,signedN(b),6.62,co,"bold");mid(off+129,y,fmtp(z$q12[i]),6.23,ink)
        }
      }
      ln(180,24,180,141,hair,.56)
    }
    # Bivariate label allocations. A common regular hexagonal lattice across studies.
    # Each draw is used once, with identical AD labels for both scores and both regions.
    hexR<-0.087
    binPair<-function(i){
      r<-regs[[i]][3];h<-perms[perms$comparison==r,]
      x<-h$D34;y<-h$D14;dx<-sqrt(3)*hexR;dy<-1.5*hexR
      ix0<-round(x/dx);iy0<-2*round(y/(2*dy))
      ix1<-round(x/dx-0.5)+0.5;iy1<-2*round((y/dy-1)/2)+1
      even<-(x-ix0*dx)^2+(y-iy0*dy)^2 <= (x-ix1*dx)^2+(y-iy1*dy)^2
      hx<-dx*ifelse(even,ix0,ix1);hy<-dy*ifelse(even,iy0,iy1)
      check(all((x-hx)^2+(y-hy)^2 <= hexR^2+1e-10),"Hex assignment")
      g<-aggregate(rep(1,length(x)),list(x=hx,y=hy),sum)
      names(g)<-c("D34_center","D14_center","allocations")
      check(sum(g$allocations)==c(3003,924)[i],"Allocation count")
      g$percent<-100*g$allocations/nrow(h)
      data.frame(comparison=r,g)
    }
    hexData<-rbind(binPair(1),binPair(2))
    hexColors<-ramp(c("#DDEDEE","#99D8CF","#41AEA7","#106E80","#103057"))
    hexMax<-ceiling(max(hexData$percent))
    colorHex<-function(p)hexColors[1+round(160*sqrt(p/hexMax))]
    p4e<-function(){
      headp("e","Joint effects under label reassignment")
      diamond(192,4,3.15,rust,ink,.64);tx(199,4,"Observed",6.42,ink,"bold")
      tx(0,16,"Allocations per hexagon",6.1,subtle)
      rt(77,16,"0",5.76,subtle);stripe(81,16,93,5,colorHex(seq(0,hexMax,length.out=161)))
      tx(178,16,paste0(hexMax,"%"),6,subtle)
      for(j in seq_len(hexMax-1)){
        x<-81+93*j/hexMax
        mid(x,16,j,5.6,if(j<hexMax/2)ink else wht,"bold")
      }
      for(i in 1:2){
        r<-regs[[i]][3];u<-hexData[hexData$comparison==r,]
        z<-pp[pp$comparison==r,]
        x0<-c(62,184)[i];xp<-function(v)x0+26*v;yp<-function(v)71-26*v
        mid(x0,28,paste0(c("OTC − OC","EC − SSC")[i],"   ·   ",fmtN(sum(u$allocations))),6.52,ink,"bold")
        box(x0,71,93.6,70.2,"#F7FAFA")
        for(v in -1:1){
          ln(xp(v),yp(-1.35),xp(v),yp(1.35),hair,.55)
          ln(xp(-1.8),yp(v),xp(1.8),yp(v),hair,.55)
          rt(xp(-1.8)-3.6,yp(v),znum(v,0),5.8,subtle)
          tic(xp(v),112,znum(v,0))
        }
        theta<-pi/6+seq(0,5)*pi/3
        for(j in seq_len(nrow(u))){
          poly(xp(u$D34_center[j]+hexR*.978*cos(theta)),yp(u$D14_center[j]+hexR*.978*sin(theta)),colorHex(u$percent[j]))
        }
        ln(xp(0),yp(-1.35),xp(0),yp(1.35),alpha(ink,.5),.57,2)
        ln(xp(-1.8),yp(0),xp(1.8),yp(0),alpha(ink,.5),.57,2)
        mid(x0,121,"D34 effect",6.18,teal,"bold")
        diamond(xp(z$beta[z$term=="D34"]),yp(z$beta[z$term=="D14"]),3.8,rust,ink,.78)
        diamond(xp(z$beta[z$term=="D34"]),yp(z$beta[z$term=="D14"]),3.24,rust,wht,1.10)
      }
      tx(2.6,71,"D14 effect",6.18,purple,"bold","centre",90)
      mid(120,133,"All allocations keep each donor’s two regions together.",6.02,subtle)
    }
    genePairs<-do.call(rbind,lapply(1:2,function(i){
      r<-regs[[i]]
      one<-pm[pm$contrast==r[1] & pm$status=="TESTED",c("gene","beta")]
      two<-pm[pm$contrast==r[2] & pm$status=="TESTED",c("gene","beta")]
      u<-merge(one,two,by="gene",suffixes=c("_first","_second"))
      check(nrow(u)==c(47,46)[i] && all(ge%in%u$gene),"Gene pair set")
      data.frame(accession=acc[i],first=r[1],second=r[2],u,branch_member=u$gene%in%ge)
    }))
    p4f<-function(){
      headp("f","Gene effects across regions")
      dot(163,4,1.82,teal);tx(168,4,"Branch",6.15);dot(202,4,1.67,"#7992AA");tx(207,4,"Other",6.15)
      tx(0,16,"AD minus control in log₂ CPM",6.16,subtle)
      ln(160,16,172,16,muted,.84,2);tx(176,16,"Equal effects",6.14,subtle)
      for(i in 1:2){
        z<-genePairs[genePairs$accession==acc[i],];r<-regs[[i]]
        x0<-c(64,185)[i];xp<-function(x)x0+x*27.3;yp<-function(y)74-27.3*y
        mid(x0,28,paste0(acc[i],"   ·   ",nrow(z)," genes"),6.47,ink,"bold")
        for(v in -1:1){
          ln(xp(v),yp(-1.4),xp(v),yp(1.4),if(v==0)ax else thin,.54)
          ln(xp(-1.4),yp(v),xp(1.4),yp(v),if(v==0)ax else thin,.54)
          rt(xp(-1.4)-3,yp(v),znum(v,0),5.86,subtle);tic(xp(v),118,znum(v,0))
        }
        ln(xp(-1.4),yp(-1.4),xp(1.4),yp(1.4),muted,.75,2)
        for(k in 0:1){
          u<-z[z$branch_member==as.logical(k),];co<-if(k)teal else "#6B879E"
          xx<-xp(u$beta_first);yy<-yp(u$beta_second)
          ln(xx,32.9,xx,35.1,alpha(co,if(k).98 else .55),if(k)1 else .62)
          ln(xp(1.4)+1.4,yy,xp(1.4)+3.6,yy,alpha(co,if(k).98 else .55),if(k)1 else .62)
          dot(xx,yy,if(k)2.06 else 1.64,alpha(co,if(k)1 else .7),wht,.41)
        }
        labpos<-if(i==1)rbind(c(-29,52),c(-29,80),c(29,42.5),c(25,90)) else
                         rbind(c(27,93),c(-28,62),c(19,46),c(-11,106))
        for(j in 1:4){
          id<-c("QPRT","HAAO","KYNU","NAMPT")[j];w<-z[z$gene==id,]
          xx<-xp(w$beta_first);yy<-yp(w$beta_second)
          lx<-x0+labpos[j,1];ly<-labpos[j,2]
          aim<-lx-5*sign(lx-xx)
          ln(aim,ly,xx,yy,wht,1.15)
          ln(aim,ly,xx,yy,teal,.56)
          dot(xx,yy,2.1,teal,wht,.48)
          box(lx,ly,if(j==4)22 else 17.6,6.45,wht)
          mid(lx,ly,id,5.95,teal,"bold.italic")
        }
        tx(x0-54,74,r[2],6.45,ink,"bold","centre",90)
        mid(x0,118+8,r[1],6.5,ink,"bold")
      }
      mid(120.5,135,"No gene passed BH correction across 300 planned tests.",6.11,subtle)
    }
    s4a<-function(){
      headp("a","Age overlap by diagnosis")
      dot(176,4,1.9,ink);tx(181,4,"Female",6)
      dot(213,4,1.9,wht,ink,.85);tx(218,4,"Male",6)
      axx<-function(z)69+(z-60)*5
      for(k in 1:2){
        m<-pairedY(k,"nuclei");b<-c(29,69)[k]
        tx(0,b-10,acc[k],6.3,ink,"bold")
        i<-m$group=="AD";lo<-max(min(m$age[i]),min(m$age[!i]));hi<-min(max(m$age[i]),max(m$age[!i]))
        if(hi>lo)box((axx(lo)+axx(hi))/2,b+6,axx(hi)-axx(lo),26,"#E8F4F1") else ln(axx(lo),b-7,axx(lo),b+19,teal,.87,2)
        for(j in 1:2){
          z<-m[m$group==gg[j],];xx<-axx(z$age);yy<-b+(j-1)*12
          tx(0,yy,gg[j],6.0,gcols[j],"bold");rt(59,yy,paste(range(z$age),collapse="–"),6.0,subtle)
          ln(axx(60),yy,axx(92),yy,hair,.53)
          for(u in unique(xx)){
            w<-which(xx==u);pos<-yy+(seq_along(w)-mean(seq_along(w)))*4.0
            dot(u,pos,1.76,ifelse(z$female[w],gcols[j],wht),gcols[j],.82)
          }
        }
      }
      for(i in seq(60,90,5))tic(axx(i),94,i)
      tx(0,94,"Age (years)",6.1,subtle)
      tx(0,109,"Age ranges meet at 73 in GSE148822 and overlap at 73–87 in GSE160936.",6.05,subtle)
    }
    s4b<-function(){
      headp("b","Potential sample overlap")
      tx(0,17,"GSE160936 compared with GSE264648, Supplementary data S2",6.06,subtle)
      tx(0,33,"Matching variables",6.0,ink,"bold")
      mid(121,33,"Samples",6.0,ink,"bold");mid(198,33,"Donor pairs",6.0,ink,"bold")
      for(i in 1:2){
        y<-c(50,71)[i]
        tx(0,y,c("Region, Aβ and pTau","Also requiring RIN")[i],6.1)
        for(j in 1:2){
          x<-c(89,168)[j]
          n<-c(24,12)[j];v<-overlap[i,c("matched_samples","concordant_pairs")[j]]
          elev<-seq_len(n)-1;nx<-if(j==1)12 else 6;by<-if(j==1)3.37 else 6
          box(x+(elev%%nx)*by,y-2+4.1*(elev%/%nx),if(j==1)2.94 else 5.3,3.55,ifelse(elev<v,if(i==1)teal else navy,thin))
          tx(x+if(j==1)42 else 36,y,paste0(v,"/",n),6.42,if(i==1)teal else navy,"bold")
        }
      }
      tx(0,91,"Concordant measurements suggest possible tissue reuse.",6.28,ink,"bold")
      tx(0,105,"No shared donor key was verified. GSE264648 was excluded.",6.2,subtle)
    }
    s4c<-function(){
      headp("c","Sensitivity to model and cell definition")
      tx(0,17,"AD minus control estimates on the same PFC reference scale",6.22,subtle)
      labs<-c("Main","Age + sex","500–2,500","C1","C1/4/7","Source QC")
      mods<-c("Primary","Age_sex","Feature500_2500","C1_only","Expanded_C147","SourceQC_core")
      ii<-list(1:3,c(1,2,4,5,6))
      for(k in 1:2){
        off<-c(0,132)[k];mid(off+66,31,acc[k],6.35,ink,"bold")
        x<-off+seq(24,115,length.out=length(ii[[k]]))
        for(b in 1:2){
          h<-c(60,110)[b];y0<-function(z)h-z*17.8
          if(b==1)box(mean(range(x)),h,diff(range(x))+12,42,"#F1F8F7") else box(mean(range(x)),h,diff(range(x))+12,42,"#F7F3F8")
          tx(off+2,h,ds[b],6.0,dcols[b],"bold","centre",90)
          for(u in -1:1){
            ln(min(x)-5,y0(u),max(x)+5,y0(u),if(u==0)ax else hair,.56,if(u==0)2 else 1)
            rt(min(x)-9,y0(u),znum(u,0),5.5,subtle)
          }
          for(hh in 1:3){
            r<-regs[[k]][hh]
            A<-details[details$comparison==r & details$term==ds[b],]
            y<-A$beta[match(mods[ii[[k]]],A$model)]
            check(all(is.finite(y)),"Sensitivity plot")
            cl<-c(region_colors[2*k-1],region_colors[2*k],ink)[hh];curve(x,y0(y),cl,.87)
            if(hh==3)for(v in seq_along(x))diamond(x[v],y0(y[v]),2.36,wht,cl,.8) else dot(x,y0(y),1.85,cl,wht,.4)
          }
        }
        for(j in seq_along(x))tx(x[j]+1,135,labs[ii[[k]][j]],5.45,ink,"plain","right",28)
        bullet(off+13,160,regs[[k]][1],region_colors[2*k-1]);bullet(off+44,160,regs[[k]][2],region_colors[2*k])
        diamond(off+77,160,2.34,wht,ink,.81);tx(off+82,160,namesShort[k*3],6.1)
      }
    }
    s4d<-function(){
      headp("d","Influence of each donor")
      tx(0,17,"Shift in the AD effect after excluding one paired donor",6.22,subtle)
      for(k in 1:2){
        h<-c(39,106)[k];z<-loo[loo$accession==acc[k],]
        u<-unique(z$omitted[order(z$group=="AD")]);n<-length(u)
        g<-z$group[match(u,z$omitted)];xx<-seq(57,221,length.out=n);w<-diff(xx)[1]
        tx(0,h-11,acc[k],6.14,ink,"bold")
        for(j in 1:2){
          v<-xx[g==gg[j]];bar(min(v)-w*.46,h-6,max(v)-min(v)+w*.92,gcols[j])
          mid(mean(v),h-11,paste0(gg[j],"  ",length(v)),5.9,gcols[j],"bold")
        }
        for(b in 1:2)for(i in 1:3){
          r<-regs[[k]][i];y<-h+(b-1)*23.25+7*(i-1)
          if(i==2)tx(0,y,ds[b],6.0,dcols[b],"bold")
          rt(47,y,namesShort[3*k-3+i],5.7,subtle)
          a<-z[z$comparison==r,]
          sh<-a[[ds[b]]][match(u,a$omitted)]-pp$beta[pp$comparison==r & pp$term==ds[b]]
          check(max(abs(sh))<=.5,"Influence scale")
          box(xx,y,w-.58,6.55,coldiv(sh,.5))
        }
      }
      tx(0,159,"Omitted − full",6.15,subtle);stripe(61,155,110,4.4,div)
      for(v in c(-.5,0,.5))tic(116+110*v,163,signedN(v,1))
    }
    s4e<-function(){
      headp("e","Paired regional contrasts under label reassignment")
      tx(0,17,"All allocations preserving AD and control counts within each study",6.15,subtle)
      for(k in 1:2){
        off<-c(0,137)[k];r<-regs[[k]][3];g<-perms[perms$comparison==r,]
        mid(off+75,31,paste0(namesShort[k*3],"   ·   ",fmtN(nrow(g))," allocations"),6.23,ink,"bold")
        xp<-function(z)off+76+z*28
        for(b in 1:2){
          if(k==1)tx(0,c(57,103)[b],ds[b],6.2,dcols[b],"bold")
          y<-c(74,120)[b];cl<-dcols[b]
          val<-g[[ds[b]]];ef<-pp[pp$comparison==r&pp$term==ds[b],]
          breaks<-seq(-2,2,by=.1)
          bins<-hist(val,breaks=breaks,plot=FALSE)
          hei<-bins$counts/max(bins$counts)*27
          box(xp(bins$mids),y-hei/2,2.55,hei,alpha(cl,.65))
          ln(xp(-2),y,xp(2),y,ax,.56);ln(xp(0),y,xp(0),y-30,ax,.6,2)
          ln(xp(ef$beta),y,xp(ef$beta),y-31,rust,1)
          diamond(xp(ef$beta),y-31,2.6,rust,wht,.36)
          rt(xp(2),y-31,znum(ef$fraction_extreme,3),6.15,ink,"bold")
        }
        for(v in -2:2)tic(xp(v),128,znum(v,0))
      }
      diamond(6,143,2.45,rust);tx(12,143,"Observed",6.12)
      rt(272,143,"Labels give the two-sided tail fraction.",6.1,subtle)
      tx(0,153,"Age imbalance limits the exchangeability of diagnosis labels.",6.05,subtle)
    }
    s4f<-function(){
      headp("f","Multiplicity in the 50-gene screen")
      tx(0,17,"280 estimable tests across 300 planned positions",6.1,subtle)
      z<-pm[order(pm$p,na.last=NA),];v<- -log10(z$p);u<- -log10(seq_along(v)/300)
      xp<-function(z)24+z*68;yp<-function(z)115-z*20.1
      for(j in 0:4){ln(xp(0),yp(j),xp(2.55),yp(j),thin,.5);rt(19,yp(j),j,5.65,subtle)}
      for(j in seq(0,2.5,by=.5))tic(xp(j),122,znum(j,1))
      ln(xp(0),yp(0),xp(2.55),yp(2.55),muted,.74,2)
      ln(xp(0),yp(-log10(.05)),xp(2.55),yp(2.55-log10(.05)),rust,.92)
      dot(xp(u),yp(v),1.34,alpha(navy,.68))
      dot(xp(u[1]),yp(v[1]),2.46,rust,wht,.55)
      tx(4,74,"−log₁₀ P",6.1,ink,"plain","centre",90)
      mid(109,132,"−log₁₀ (rank / 300)",6.12,subtle)
      tx(29,31,"20 nominal P < 0.05",6.15,ink,"bold")
      tx(29,43,"0 global BH q < 0.05",6.15,ink,"bold")
      rt(190,62,"CD68, OTC",6.15,rust,"bold.italic")
      ln(189,58,xp(u[1]),yp(v[1])+3,rust,.63)
      ln(9,143,19,143,rust,1);tx(23,143,"BH boundary",5.99,subtle)
      ln(111,143,121,143,muted,.76,2);tx(125,143,"Rank reference",5.99,subtle)
      tx(0,154,"CD68   q = 0.031 within OTC, 0.184 across all tests.",6.12,ink)
    }
    coords<-rbind(c(6,5,275,164),c(292,5,212,164),c(6,181,156,141),c(174,181,330,141),
      c(6,335,240,138),c(263,335,241,138),
      c(6,5,246,116),c(267,5,237,116),c(6,136,256,166),c(277,136,227,166),
      c(6,317,274,156),c(297,317,207,156))
    fns<-list(p4a,p4b,p4c,p4d,p4e,p4f,s4a,s4b,s4c,s4d,s4e,s4f)
    ids0<-c(paste0("Figure4",letters[1:6]),paste0("FigureS4",letters[1:6]))
    compose<-function(supp=FALSE){
      for(i in (if(supp)7:12 else 1:6))place(fns[[i]],coords[i,1],coords[i,2],coords[i,3],coords[i,4])
      for(y in if(supp)c(127,309) else c(174,328))bar(6,y,498,hair)
    }
    draw <- function(nm,fn,w,h,type){
      path <- file.path(fd,paste0(nm,"_v3.2",switch(type,pdf=".pdf",png="_300dpi.png",tiff="_600dpi.tiff")))
      wi <- w*fac/72;hi <- h*fac/72
      if(type=="pdf")grDevices::cairo_pdf(path,width=wi,height=hi,bg="white",family="sans",fallback_resolution=600)
      if(type=="png")grDevices::png(path,width=wi,height=hi,units="in",res=300,bg="white",type="cairo")
      if(type=="tiff")grDevices::tiff(path,width=wi,height=hi,units="in",res=600,bg="white",type="cairo",compression="lzw")
      on.exit(grDevices::dev.off());grid::grid.newpage();push(0,0,w,h);fn();grid::popViewport()
    }
    for(t0 in c("pdf","png","tiff")){
      note("Export ",t0," | main, supplement and twelve panels")
      draw("Figure4",function()compose(FALSE),W,478,t0)
      draw("FigureS4",function()compose(TRUE),W,478,t0)
      for(j in seq_along(fns)){
        wj <- coords[j,3];hj <- coords[j,4]
        draw(file.path("Panels",ids0[j]),function()place(fns[[j]],5,4,wj,hj),wj+10,hj+8,t0)
      }
    }
    upper <- TRUE
    dir.create(file.path(share,"Uppercase"),showWarnings=FALSE)
    for(t0 in c("pdf","png","tiff")){
      draw("../Uppercase/Figure4A-F",function()compose(FALSE),W,478,t0)
      draw("../Uppercase/FigureS4A-F",function()compose(TRUE),W,478,t0)
    }
    upper <- FALSE
    # Manuscript copy and plotted evidence. Guard against mismatched upstream runs.
    oneline<-function(z)paste0(znum(z$beta,3)," (95% CI ",znum(z$lo,3)," to ",znum(z$hi,3),")")
    row0<-function(z,k,r)z[z$term==k & z$comparison==r,]
    foc<-row0(pp,"D14",reg[3]);adj0<-row0(subset(sens,model=="Age_sex"),"D14",reg[3])
    oth<-row0(pp,"D14",reg[6]);cd<-subset(pm,gene=="CD68" & contrast=="OTC")
    check(sum(pp$q12<.05)==0 && sum(pp$p<.05)==1 && foc$p<.05 &&
     all(pp$interval_includes_zero[pp$kind=="Region"])&&sum(pm$q_contrast<.05,na.rm=TRUE)==1 &&
     near(pp$beta,c(.49743,.9031,.28318,-.0328,-.2143,-.93594,-.15307,-.46905,-.51749,-.51184,-.36442,-.04279),.0001)&&
     near(adj0$beta,-.8102385,1e-5)&&all(elig$passes_strict),"Text was written for a different analysis. Inspect the new data.")
    dd1<-pairedY(1,"D14")
    cs1<-comp[comp$comparison==reg[3],]
    check(near(cs1$beta[match(c("M1","M4"),cs1$term)],c(-0.234,0.702),0.0005),"Component text")
    fmt4<-function(k){x<-mainStats(k);paste(signedN(x$beta[x$kind=="Region"],2),collapse=", ")}
    txt(c("Cortical microglial branch contrasts across two external cohorts",
      "We examined 54 cortical samples containing 160,900 microglial nuclei across two previously analyzed studies. GSE148822 contributed paired occipital (OC) and occipitotemporal (OTC) samples from 10 donors with Alzheimer’s disease (AD) and 5 controls. GSE160936 contributed paired somatosensory (SSC) and entorhinal (EC) samples from 6 donors with AD and 6 controls. Neither study provided a matched prefrontal comparison or corresponding MG0 and MG2 labels (Fig. 4a,b).",
      paste0("In the prefrontal cortex, both lateAD versus nonAD estimates had intervals spanning zero (D34, −0.212 and D14, −0.033). The external AD–control estimate for D34, the KYNU–HAAO score minus standardized QPRT expression, was positive in OC and OTC and negative in SSC and EC (",fmt4("D34"),", respectively). For D14, standardized NAMPT minus standardized QPRT expression, the estimates were ",fmt4("D14")," in the same order. All eight regional 95% confidence intervals included zero (Fig. 4c,d)."),
      paste0("The mean within-donor OTC minus OC difference in D14 was ",znum(mean(dd1$delta[dd1$group=="AD"]),3)," in AD and ",znum(mean(dd1$delta[dd1$group=="Control"]),3)," in controls. The between-group difference was ",oneline(foc),", with P = ",znum(foc$p,3)," and Benjamini–Hochberg q = ",znum(foc$q12,3)," across 12 tests. The component estimates were −0.234 for M1 and +0.702 for M4 (Fig. 4c). The corresponding EC minus SSC estimate was ",oneline(oth)," (Fig. 4d,e). No branch contrast met the 5% false discovery threshold (Supplementary Table S4)."),
      paste0("In GSE148822, the age ranges overlapped only at 73 years. The age- and sex-adjusted D14 estimate for OTC minus OC was ",oneline(adj0),". The unadjusted estimate remained negative after each donor deletion (range ",znum(foc$loo_min,3)," to ",znum(foc$loo_max,3),"). In the separate gene screen, 20 of 280 estimable comparisons had P < 0.05. None passed correction across 300 planned tests, including CD68 in OTC (within-contrast q = ",znum(cd$q_contrast,3),", global q = ",znum(cd$q_family,3),", Figs. 4f and S4a,c–f)."),
      "Region and pathology measurements uniquely matched records in the published GSE264648 metadata for 21 of 24 GSE160936 samples. For 10 of 12 donors, both regions matched the same source code. Donor independence remained unresolved, and we excluded GSE264648 from the expression analysis (Fig. S4b)."),"Result4_EN")
    txt(c("Figure 4. Microglial branch contrasts across four cortical regions.",
      "a  Each sector represents one donor. The rim identifies controls (Ctrl) and donors with Alzheimer’s disease (AD). Within each group, donors are ordered by combined nuclear yield. The rings show differences between occipitotemporal and occipital cortex (OTC − OC) or entorhinal and somatosensory cortex (EC − SSC).",
      "b  Thin lines link samples from one donor. Thick lines and open circles indicate group means. Both studies provide regional comparisons outside the prefrontal cortex (PFC). Neither provides a matched MG2 versus MG0 comparison.",
      "c  AD minus control estimates for the standardized KYNU–HAAO score (M3), QPRT (M4) and NAMPT (M1). Rows with two region codes compare within-donor regional differences between groups.",
      "d  D34 and D14 subtract M4 from M3 and M1, respectively. Circles mark regional estimates and diamonds mark paired regional contrasts. Bands from dark to light show pointwise 50%, 80% and 95% confidence intervals (CIs) based on HC3 standard errors. Benjamini–Hochberg (BH) adjustment covers all 12 comparisons.",
      "e  Hexagons show the percentage of all diagnosis label allocations yielding each combination of D34 and D14 effects for the regional differences. Diamonds mark the observed estimates. The plots are descriptive because age imbalance limits exchangeability.",
      "f  Each point represents one panel gene estimable in both regions of the same study. Teal highlights the four branch genes. Marginal ticks show individual effects. Dashed lines indicate equality. CPM, counts per million.",
      "Figure S4. Sample provenance, sensitivity analyses and multiplicity.",
      "a  Age and sex by group. The dashed line and shading mark the intersection of observed age ranges in each cohort.",
      "b  Filled units count unique matches to published specimen measurements in Fancy et al., Supplementary data S2. A pair requires two regions matching the same source donor code. Aβ, amyloid-β. pTau, phosphorylated tau. RIN, RNA integrity number. These checks cannot establish donor identity.",
      "c  Lines connect estimates across alternative specifications for each region or regional difference. Age + sex adjusts the main model. The remaining columns vary cell selection. C1 and C1/4/7 denote cluster selections. Source QC retains clusters 1 and 4 without the additional singlet restriction.",
      "d  Each column represents one donor removed from both regions. Cells show the refitted estimate minus the full estimate. Blue indicates a decrease and orange an increase. The same donor order applies to all six rows within each study.",
      "e  Histograms show the AD–control differences in paired regional scores across all group-label allocations. Each histogram is scaled to its own maximum. Diamonds mark observed estimates. Tail fractions count allocations with absolute effects at least as large as observed.",
      "f  Ranked two-sided P values for the 50-gene panel are plotted against rank divided by 300 on negative log scales. The dashed line marks equality and the solid line marks the 5% BH boundary. Twenty unavailable tests retain their planned positions."),"Legends_EN")
    txt(c("Supplementary Methods",
       "We aggregated singlet counts by donor and brain region within each study. We used reconstructed microglial cluster 0 in GSE148822 and clusters 1 and 4 in GSE160936 (1, 2). For GSE148822, we used emptyDrops because we could not reproduce the original read-level filtering. We did not transfer Sun state labels. The external single-gene results had been examined before this analysis.",
       "We excluded the three donors classified separately as CTR+ in GSE148822 before normalization. Both regions had to contribute at least 20 nuclei. The smallest sample in the primary analysis contained 105 nuclei. We verified sample pairing, diagnosis, age, sex, library totals and the number of expressed features. Each donor contributed one observation per model. We did not pool studies or count regions as independent replications.",
       "Within each study and cell definition, we estimated trimmed mean of M-values (TMM) factors across both regions from the full count matrix. We used edgeR log₂ counts per million (CPM) with a prior count of 2. We required a unique feature, ≥1 CPM in at least three donors in each relevant region and positive outcome variance. All four fixed genes also passed a separate edgeR filterByExpr check by region and diagnosis.",
       "We used gene means and standard deviations from 194 nonAD donors with ≥20 prefrontal microglial nuclei in the Sun cohort (3). M3 was the mean of the KYNU and HAAO z scores, centered and divided by its PFC reference SD (0.6940). M4 and M1 were the QPRT and NAMPT z scores. We formed D34 = M3 − M4 and D14 = M1 − M4 within each sample. External models treated those reference values as fixed. We did not compare absolute expression levels across studies.",
       "We fitted diagnosis-only linear models to each regional score and to the paired OTC − OC and EC − SSC differences, with controls as the reference. We used HC3 standard errors and two-sided t tests with residual degrees of freedom. Figure 4d shows nested pointwise 50%, 80% and 95% intervals from the same model. We used 95% intervals for reporting. BH adjustment covered both contrasts across six comparisons. We also calculated Holm and Benjamini–Yekutieli adjustments over the same 12 positions. The three constituent branches formed a separate 18-test family.",
       "Separate sensitivity families covered age and sex adjustment, unstandardized log₂ CPM contrasts and scaling to pooled within-study control samples (12 each). The latter intervals condition on the fitted local scale. We also evaluated 500–2,500 detected features before mitochondrial gene removal in GSE148822 and three alternate definitions in GSE160936 (24 tests total). We held normalization fixed for donor deletions. For descriptive calibration, we enumerated all label allocations with fixed group sizes, keeping each donor’s two regions together. Each allocation used the same labels for D34 and D14. Hexagon color encodes the square root of the allocation fraction, with the scale labeled in percent. Age imbalance limits exchangeability.",
       "We repeated the earlier 50-gene screen using limma with empirical Bayes moderation across eligible features and an abundance trend. Paired models used mean abundance across both regions. Global BH adjustment retained 300 positions, including unavailable tests. The 50-test adjustments within a comparison were secondary.",
       "We compared GSE160936 metadata with the 49 specimens in the source table for GSE264648 (4). We required unique matches on region and both amyloid-β and phosphorylated tau measurements rounded to three decimals. We repeated the check with RIN to one decimal. We did not assume that unmatched records represented independent donors.",
       paste0("Analyses used R ",getRversion(),", edgeR ",packageVersion("edgeR")," and limma ",packageVersion("limma"),".")),"Supplementary_Methods_EN")
    txt(c("1. Gerrits E et al. Distinct amyloid-β and tau-associated microglia profiles in Alzheimer’s disease. Acta Neuropathol. 2021. https://doi.org/10.1007/s00401-021-02263-w",
       "2. Smith AM et al. Diverse human astrocyte and microglial transcriptional responses to Alzheimer’s pathology. Acta Neuropathol. 2022. https://doi.org/10.1007/s00401-021-02372-6",
       "3. Sun N et al. Human microglial state dynamics in Alzheimer’s disease progression. Cell. 2023. https://doi.org/10.1016/j.cell.2023.08.037",
       "4. Fancy NN et al. Characterisation of premature cell senescence in Alzheimer’s disease using single nuclear transcriptomics. Acta Neuropathol. 2024. Supplementary file 15, S2. https://doi.org/10.1007/s00401-024-02727-9"),"References_EN")
    put(data.frame(panel=c(paste0("4",letters[1:6]),paste0("S4",letters[1:6])),
      table=c("03, 04","04, 16","10","09, 19","09, 20","07, 21","04","17","09, 11","09","09","07, 13"),
      local=c("Donor_scores, Ring_tracks","Donor_scores","none","none","Allocations","none","Donor_scores","Embedded S2 measurement extract","none","Deletion_estimates","Allocations","none")),"18_Figure_index")
    put(CI4,"19_Figure4d_intervals")
    put(hexData,"20_Figure4e_hexagons")
    put(genePairs,"21_Figure4f_region_pairs")
    rt0<-do.call(rbind,lapply(1:2,function(i)data.frame(accession=acc[i],clockwise=seq_len(nrow(ringData[[i]])),ringData[[i]])))
    put(rt0,"Ring_tracks",priv)
    # Optional offline viewer. Only anonymous plot positions are used, with no source IDs.
    svgpath<-file.path(fd,"Figure4_v3.2.svg")
    savevector<-function(){
      grDevices::svg(svgpath,width=W/72,height=478/72,family="sans",bg="white",onefile=FALSE)
      on.exit(grDevices::dev.off())
      grid::grid.newpage();push(0,0,W,478);compose(FALSE);grid::popViewport()
    }
    savevector()
    figureSVG<-readLines(svgpath,warn=FALSE,encoding="UTF-8")
    figureSVG<-figureSVG[seq(which(grepl("<svg ",figureSVG,fixed=TRUE))[1],length(figureSVG))]
    samplesForView<-do.call(rbind,lapply(1:2,function(i){
      n<-pairedY(i,"nuclei")
      ord<-order(match(n$group,gg),n$r1+n$r2)
      m<-data.frame(study=i,position=seq_len(nrow(n)),group=n$group[ord])
      for(k in ringOrder){
        z<-pairedY(i,k)[ord,]
        m[[paste0(k,"L")]]<-z$r1;m[[paste0(k,"R")]]<-z$r2
        check(near(z$delta,ringData[[i]][[k]]),"Viewer linkage")
      }
      m
    }))
    jsTable<-function(z,key){
      # Limit embedded fields to safe codes and numeric values.
      a<-lapply(z,function(x){
        if(is.numeric(x))return(sprintf("%.11g",x))
        check(all(grepl("^[A-Za-z0-9_.+-]+$",as.character(x))),"Unexpected code in viewer")
        paste0('"',as.character(x),'"')
      })
      rows<-vapply(seq_len(nrow(z)),function(i)paste0("{",paste(names(a),vapply(a,function(x)x[i],character(1)),sep=":",collapse=","),"}"),character(1))
      paste0("const ",key,"=[",paste(rows,collapse=","),"];")
    }
    doc0<-r"---(<!doctype html>
<html lang="en"><head><meta charset="UTF-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Figure 4 · Paired cortical profiles</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f3f6f7;color:#132b3c;font:15px/1.5 Arial,sans-serif;font-variant-numeric:tabular-nums}
main{width:min(1500px,97%);margin:18px auto;display:grid;grid-template-columns:minmax(0,1fr) 316px;gap:16px;align-items:start}
section,aside{background:white;border:1px solid #d3dfe4}section{padding:5px}section>svg{display:block;width:100%;height:auto}
aside{padding:19px;position:sticky;top:14px;max-height:96vh;overflow:auto}
h1{font-size:22px;line-height:1.15;margin:7px 0 9px}h2{font-size:18px;margin:10px 0 0}b{font-weight:700}
p{margin:7px 0 12px;color:#415765;font-size:13px}.k{color:#00766f;letter-spacing:1.7px;font-size:11px;font-weight:700}button,select{font:inherit;background:white;border:1px solid #b4c7cf;color:#123247;border-radius:4px;padding:6px;cursor:pointer}
select{width:100%;font-size:14px}button{flex:1;font-size:13px}button:hover{background:#e9f4f2}
nav{display:flex;gap:6px;margin:9px 0 17px}#detail{border-top:2px solid #00766f;padding:9px 0}
table{width:100%;font-size:13px;border-collapse:collapse}td,th{text-align:right;padding:5px 2px;border-bottom:1px solid #e2ebef}
td:first-child,th:first-child{text-align:left}th{font-size:12px}small{display:block;color:#496371;font-size:12px;margin-top:10px}
.hot{cursor:pointer;fill:transparent;stroke:transparent;stroke-width:.7}.hot:hover{stroke:#294d63;fill:#a4c6ca33}
@media(max-width:960px){main{display:flex;flex-direction:column;width:100%;margin:0;gap:6px}section,aside{width:100%}aside{position:static;max-height:none}#detail{max-width:580px}}
@media print{aside{display:none}main,section{border:none;display:block;margin:0;width:100%;padding:0}#hits,#focus-layer{display:none}}
</style></head><body><main><section aria-label="Scientific figure">
)---"
    doc1<-r"---(
</section><aside><div class="k">FIGURE 4 &nbsp; / &nbsp; DATA VIEW</div>
<h1>Paired cortical profiles</h1>
<p>Choose a donor sector or line, a model row, a hexagon or a gene. Use the menu to reach overlapping points.</p>
<select id="choose" aria-label="Select observation"></select>
<nav><button id="prev">Previous</button><button id="next">Next</button><button id="clear">Overview</button></nav>
<div id="detail" aria-live="polite"></div>
<small>Blue denotes controls and orange denotes AD in panels a and b. Donor numbers give clockwise positions within each study. No identifiers are shown.</small>
<small>These cohorts provide regional context. A matched PFC comparison and MG2 versus MG0 labels were unavailable.</small>
</aside></main><script>
)---"
    doc2<-r"---(
const svg=document.querySelector("section svg"),menu=document.getElementById("choose"),out=document.getElementById("detail");
const add=(p,t,attrs={})=>{const el=document.createElementNS("http://www.w3.org/2000/svg",t);for(const a in attrs)el.setAttribute(a,attrs[a]);p.appendChild(el);return el};
const hits=add(svg,'g',{id:"hits"}),focusG=add(svg,'g',{id:"focus-layer","pointer-events":"none"});
const fmt=x=>x.toFixed(3).replace('-','−'), sn=x=>(x>0?'+':'')+fmt(x);
const options=[],labs=["GSE148822","GSE160936"],regions=[['OC','OTC'],['SSC','EC']],cols=['#265D99','#BC5023'],ts=['M3','M4','M1','D34','D14'];
const rows=["OC","OTC","OTC_minus_OC","SSC","EC","EC_minus_SSC"],pretty=x=>x.replace('_minus_',' − ');
let last='';function pick(id){last=id;menu.value=id;focusG.replaceChildren();out.innerHTML=options[+id].show()}
function entry(label,show){const n=options.length;options.push({label,show});const o=document.createElement("option");o.value=n;o.textContent=label;menu.appendChild(o);return n}
function hit(id,kind,attrs){const el=add(hits,kind,{...attrs,class:'hot'});el.addEventListener('click',()=>pick(id));add(el,'title').textContent=options[id].label}
const ring=(x,y,r=3.25)=>{add(focusG,'circle',{cx:x,cy:y,r,stroke:'white','stroke-width':1.9,fill:'none'});add(focusG,'circle',{cx:x,cy:y,r,stroke:'#112e3d','stroke-width':.85,fill:'none'})};
const frame=(x,y,w,h)=>add(focusG,'rect',{x,y,width:w,height:h,fill:'#00766f0b',stroke:'#124858','stroke-width':.86});
function table(head,rows){return '<table><thead><tr>'+head.map(x=>'<th>'+x+'</th>').join('')+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table>'}
function card(tag,title,content){return '<div class="k">'+tag+'</div><h2>'+title+'</h2>'+content}
entry('Overview',()=>card('TWO EXTERNAL COHORTS','27 donors · 54 samples','<p>Each donor contributed two regions. The analysis includes 160,900 microglial nuclei.</p>'+table(['Region pair','Control','AD'],[['OTC − OC',5,10],['EC − SSC',6,6]])+'<p>All 12 branch contrasts had BH q ≥ 0.278 after rounding. Select a row to see the estimate and confidence intervals.</p><p><b>D34</b> subtracts M4 from M3.<br><b>D14</b> subtracts M4 from M1.</p><p>M3 combines KYNU and HAAO. M4 and M1 represent QPRT and NAMPT.</p>'));
for(const d of donors){
const c=d.study-1,g=Number(d.group==='AD'),n=c?12:15,m=c?6:5,w=316/n,s=20.5+w*(d.position-1)+g*3,cx=c?214:73,cy=93.5;
const pt=(r,a)=>[cx+r*Math.sin(a*Math.PI/180),cy-r*Math.cos(a*Math.PI/180)];
const path='M'+pt(19.7,s)+' L'+pt(59,s)+' A59 59 0 0 1 '+pt(59,s+w)+' L'+pt(19.7,s+w)+' A19.7 19.7 0 0 0 '+pt(19.7,s)+'Z';
const lines=['D34','D14'].map((k,j)=>{const x=292+(c?139:40)+(g?2.6:-2.6),y=5+(j?132.5:64.5),u=j?7.12:12;return {x1:x,x2:x+56,y1:y-u*d[k+'L'],y2:y-u*d[k+'R']}});
const name=labs[c]+' · '+d.group+' · '+d.position;
const id=entry(name,()=>{add(focusG,'path',{d:path,stroke:'#142e3a','stroke-width':1,fill:'none'});for(const l of lines){for(const [color,size] of [['white',2.4],[cols[g],1.45]])add(focusG,'line',{...l,stroke:color,'stroke-width':size});ring(l.x1,l.y1,2.2);ring(l.x2,l.y2,2.2)}
return card('A + B   /   '+labs[c],d.group+' · Donor '+d.position,'<p>Regional scores for the same donor</p>'+table(['Score',...regions[c],'Δ'],ts.map(k=>[k,fmt(d[k+'L']),fmt(d[k+'R']),sn(d[k+'R']-d[k+'L'])]))+'<p>Δ = '+regions[c][1]+' − '+regions[c][0]+'. Differences use unrounded values.</p>')});
hit(id,'path',{d:path});for(const l of lines){hit(id,'line',{...l,style:'stroke:transparent;stroke-width:2.1;pointer-events:stroke'})}}
for(const [idx,r] of rows.entries()){
const y=181+[43,58,73,91.5,106.5,121.5][idx];const a=components.filter(v=>v.comparison===r);
for(const [j,t] of ['D34','D14'].entries()){
 const z=intervals.find(v=>v.comparison===r&&v.term===t),x=j?356:207,b=t==='D34'?'M3':'M1',title=t+' · '+pretty(r);
 const id=entry(title,()=>{frame(6,y-7.6,155,15.2);frame(x,y-7.6,146,15.2);
 return card('C + D   /   '+z.accession,title,'<p>AD minus control, '+b+' − M4</p>'+table(['Component','Estimate'],a.map(v=>[v.term,sn(v.beta)]).concat([[t,'<b>'+sn(z.beta)+'</b>']]))+'<p>Two-sided P = '+fmt(z.p)+' &nbsp; BH q = '+fmt(z.q12)+'</p>'+table(['HC3 CI','Lower','Upper'],[50,80,95].map(l=>[l+'%',fmt(z['lo'+l]),fmt(z['hi'+l])]))+'<p>BH adjustment covers 12 contrasts. The intervals are pointwise.</p>')});
 hit(id,'rect',{x,y:y-7.5,width:146,height:15});hit(id,'rect',{x:j?102:6,y:y-7.5,width:j?60:96,height:15})}}
for(const [j,c] of labs.entries()){
 const x0=263+(j?185:64),r=regions[j],list=pairs.filter(v=>v.accession===c);
 for(const a of list){
 const x=x0+27.3*a.beta_first,y=409-27.3*a.beta_second;
 const id=entry(c+' · '+a.gene,()=>{ring(x,y);return card('F   /   '+c,a.gene,'<p>AD minus control in log₂ CPM</p>'+table(['Region','Estimate'],[[r[0],sn(a.beta_first)],[r[1],sn(a.beta_second)]])+'<p>'+list.length+' genes were estimable in both regions. Marginal ticks mark the two effect estimates.</p><p>No gene met the 5% threshold across 300 planned comparisons.</p>')});
 hit(id,'circle',{cx:x,cy:y,r:2.1})}}
for(const h of bins){
const j=+(h.comparison==='EC_minus_SSC'),x=6+(j?184:62)+26*h.D34_center,y=406-26*h.D14_center;
const title=pretty(h.comparison),N=j?924:3003;
const id=entry(title+' · '+fmt(h.D34_center)+', '+fmt(h.D14_center),()=>{ring(x,y,2.5);return card('E   /   '+labs[j],title,'<p>'+h.allocations+' of '+N+' allocations ('+h.percent.toFixed(2)+'%) fell in this hexagon.</p>'+table(['Effect','Bin center','Observed'],['D34','D14'].map(k=>[k,fmt(h[k+'_center']),fmt(intervals.find(v=>v.comparison===h.comparison&&v.term===k).beta)]))+'<p>This percentage describes bin occupancy. It is not a P value. Age imbalance limits exchangeability.</p>')});
 hit(id,'polygon',{points:Array.from({length:6},(_,i)=>{const a=Math.PI/6+i*Math.PI/3;return [x+2.262*Math.cos(a),y-2.262*Math.sin(a)].join(',')}).join(' ')})}
menu.onchange=()=>pick(+menu.value);document.getElementById('clear').onclick=()=>pick(0);for(const [key,step] of [['prev',-1],['next',1]])document.getElementById(key).onclick=()=>pick((+last+step+options.length)%options.length);pick(0);
</script></body></html>)---"
    writeLines(enc2utf8(c(doc0,figureSVG,doc1,jsTable(samplesForView,"donors"),
      jsTable(comp[c("comparison","term","beta")],"components"),jsTable(CI4,"intervals"),
      jsTable(genePairs,"pairs"),jsTable(hexData,"bins"),doc2)),
      file.path(priv,"Figure4_Explore_v3.2.html"),useBytes=TRUE)
    writeLines(capture.output(sessionInfo()),file.path(share,"R_sessionInfo.txt"))
    writeLines("COMPLETE",file.path(out,"STATUS.txt"))
    note("COMPLETE | ",share)
    out
  }
  run4()
})
