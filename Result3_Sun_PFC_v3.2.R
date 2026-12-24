# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9 | Result 3 v3.2 | 供体内 MG2 与 MG0 表达差、入选与组成敏感性
# 保存至 E:/AD9/，运行 source("E:/AD9/Result3_Sun_PFC_v3.2.R", encoding="UTF-8")
# 重绘仅需 R >= 4.2 及 Cairo 图形设备。完整重算需要 edgeR >= 4.2, limma, statmod, Cairo。离线运行，不安装或覆盖包。
# 默认从 14_Result1_Sun_PFC_v3.1/20261219_173735_9708 和同级 checkpoints 读取。
# 重算同时读取 01_Stage0_Audit 中的原始 meta.rds 及 06_Stage0_1_3_2_Final_Closure/tables 的标注与 marker 表。
# 默认优先读取已完成的 R3 v3.1 时间戳输出，不重新拟合。找不到时从 R1 重建。
# 可设置 AD9_R3_RUN 指定已有 R3 v3.1 运行目录。AD9_R3_REFIT=1 强制重算。
# 可选 AD9_ROOT、AD9_R1_RUN、AD9_R1_RDS。可用 AD9_R2_RUN 指定 Result 2 v3.2 的时间戳目录作额外对照。
# 不依赖运行过 R2。重建其全状态标尺和核心结果并校验。覆盖率筛选失败的 I34/I14 保留 NA。
# 主要比较为 lateAD 与 nonAD，earlyAD 为次要。所有绘图与正文文本由分析输出生成。
# MIN50 仅用于描述。不会将单基因结果替换为分支交互。新建 16_Result3_Sun_PFC_v3.2/时间戳_进程号。
local({
  run_result3 <- function() {
    oopt <- options(stringsAsFactors=FALSE, digits=12, scipen=0, OutDec=".")
    on.exit(options(oopt),add=TRUE)
    check <- function(ok,...) if(!isTRUE(ok)) stop(...,call.=FALSE)
    check(getRversion()>="4.2.0","请使用 R 4.2 或以上版本。")
    check(all(capabilities(c("png","tiff","cairo"))),"需要 Cairo、PNG 和 TIFF 图形设备。")
    root <- Sys.getenv("AD9_ROOT","E:/AD9")
    check(dir.exists(root),"找不到项目根目录 ",root)
    root <- normalizePath(root,winslash="/")
    parent <- file.path(root,"14_Result1_Sun_PFC_v3.1")
    r1 <- Sys.getenv("AD9_R1_RUN","")
    req <- c(file.path("Local",c("PFC_donor_counts.csv","PFC_state_library_keys.csv","PFC_batch_fractions.csv",
                "TMM_MIN20.csv","TMM_MIN50.csv","Fig1E_nonAD_paired_MIN20.csv","Fig1E_nonAD_paired_MIN50.csv")),
             file.path("Share","Tables",c("Input_manifest.csv","Branch_eligibility.csv","Result2_3_expression_gates.csv",
                "Panel50_filterByExpr.csv","Panel50_definition_and_marker_overlap.csv","Design_rank_and_batches.csv")))
    complete <- function(x) all(file.exists(file.path(x,req)))
    if(!nzchar(r1)){
      r1 <- file.path(parent,"20261219_173735_9708")
      if(!complete(r1)) {
        dirs <- list.dirs(parent,recursive=FALSE,full.names=TRUE)
        dirs <- dirs[vapply(dirs,complete,logical(1))]
        check(length(dirs)==1L,"找不到唯一的完整 Result 1 运行。请用 AD9_R1_RUN 指定包含 Local 和 Share 的时间戳目录。")
        r1 <- dirs[1]
      }
    }
    check(complete(r1),"缺失 Result 1 文件 ",paste(req[!file.exists(file.path(r1,req))],collapse=", "))
    r1 <- normalizePath(r1,winslash="/")
    cp <- Sys.getenv("AD9_R1_RDS","")
    if(!nzchar(cp)){
      pointer <- file.path(r1,"Local","Raw_checkpoint_path.txt")
      nm <- if(file.exists(pointer)) basename(gsub("\\","/",trimws(readLines(pointer,n=1,warn=FALSE)),fixed=TRUE)) else "PFC_raw_5ef72c790751_281a4b7ad6c2.rds"
      cp <- file.path(dirname(r1),"checkpoints",nm)
    }
    check(length(cp)==1L && file.exists(cp),"缺少原始聚合缓存 ",cp,"。可用 AD9_R1_RDS 指定正确的 RDS。")
    parent2 <- file.path(root,"16_Result3_Sun_PFC_v3.2")
    out <- file.path(parent2,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
    if(file.exists(out)) out <- tempfile("run_",parent2)
    check(dir.create(out,recursive=TRUE,showWarnings=FALSE),"无法建立输出目录 ",out)
    share <- file.path(out,"Share"); td <- file.path(share,"Tables"); fd <- file.path(share,"Figures")
    priv <- file.path(out,"Local")
    for(j in c(td,fd,file.path(fd,"Panels"),priv))dir.create(j,recursive=TRUE,showWarnings=FALSE)
    logf <- file.path(out,"Run_log.txt")
    note <- function(...){m <- paste0(format(Sys.time(),"%H:%M:%S"),"  ",paste0(...,collapse=""))
      message(m); cat(m,"\n",file=logf,append=TRUE,sep="")}
    completeRun <- FALSE
    on.exit(if(!completeRun)note("STOPPED. Do not use incomplete output."),add=TRUE)
    note("Result 3 v3.2 | ",out);note("Result 1 | ",r1)
    writeLines(c("RUNNING","Do not use incomplete outputs."),file.path(out,"STATUS.txt"))
    read1 <- function(file,private=FALSE) read.csv(file.path(r1,if(private)"Local" else "Share/Tables",paste0(file,".csv")),
                                      check.names=FALSE,fileEncoding="UTF-8-BOM",na.strings="NA",stringsAsFactors=FALSE)
    put <- function(x,nm,dir=td) write.csv(x,file.path(dir,paste0(nm,".csv")),na="NA",row.names=FALSE,fileEncoding="UTF-8")
    bind <- function(z){ans <- do.call(rbind,unname(z));rownames(ans)<-NULL;ans}
    adj <- function(p,n,method="BH"){
      v <- rep(NA_real_,length(p)); ok <- is.finite(p)
      check(sum(ok)<=n,"校正家族大小错误")
      if(any(ok))v[ok] <- p.adjust(p[ok],method=method,n=n)
      v
    }
    dx <- c("nonAD","earlyAD","lateAD")
    orderB <- c("M3","M4","M1","D34","D14")
    testID <- c("D34","D14","I34","I14")
    members <- list(M3=c("KYNU","HAAO"),M4="QPRT",M1="NAMPT")
    genes <- unname(unlist(members))
    frozen <- c("5ef72c7907516752793fdd93ba340b95","320739eda011f960c23367bb0d2da7be",
                "281a4b7ad6c2915916fedd37f53303da","4660a41978c6b1b3c59353820f9b8354",
                "d0adf4c788b380cda80016be6b0a3c15","c1eddd6f5bb8ceaf6c970dd6b6923c2a","91ac9a614dc4f11addb1c5d7293e5490")
    man <- read1("Input_manifest"); br <- read1("Branch_eligibility"); gates <- read1("Result2_3_expression_gates")
    fil <- read1("Panel50_filterByExpr"); key <- read1("Panel50_definition_and_marker_overlap")
    ranks <- read1("Design_rank_and_batches"); panel <- key$gene
    check(identical(man$md5,frozen) && length(panel)==50L && !anyDuplicated(panel),"Result 1 输入指纹或面板不匹配。")
    for(h in c(20,50)){
      g <- gates[gates$threshold==h,]
      z <- br[br$scope=="All" & br$min_nuclei==h,]
      check(identical(g$planned_contrast,testID) && identical(g$expression_eligible,c(TRUE,TRUE,FALSE,FALSE)) &&
            identical(z$locked_all20[match(c("M1","M2","M3","M4"),z$branch)],c("NAMPT","AFMID","KYNU|HAAO","QPRT")) &&
            setequal(z$branch[z$eligible],names(members)),"表达准入发生变化，请勿替换成员或缩小校正家族。")
      zz <- fil[fil$min_nuclei==h & fil$scope!="All" & fil$gene=="QPRT",]
      check(nrow(zz)==2L && all(!zz$pass),"配对 QPRT 筛选不匹配。")
    }
    d <- read1("PFC_donor_counts",TRUE); libs <- read1("PFC_state_library_keys",TRUE)
    bf <- read1("PFC_batch_fractions",TRUE)
    ids <- d$subject_id
    check(nrow(d)==423L && !anyDuplicated(ids) && sum(d$All)==66594 && all(complete.cases(d)) &&
          all(d$age>0 & d$pmi>=0) && setequal(d$sex,c("Female","Male")) && setequal(d$diagnosis,dx),
          "PFC 供体或协变量不匹配。")
    d$diagnosis <- factor(d$diagnosis,levels=dx);d$sex <- factor(d$sex,levels=c("Female","Male"))
    # Redraw only when the R3 output is complete. The original csvs are never overwritten.
    home3 <- file.path(root,"16_Result3_Sun_PFC_v3.1")
    src3 <- Sys.getenv("AD9_R3_RUN","")
    canRead <- function(z){
      s <- file.path(z,"STATUS.txt")
      file.exists(s)&&identical(trimws(readLines(s,n=1L,warn=FALSE)),"COMPLETE")&&
        all(file.exists(file.path(z,c("Local/Donor_data.csv","Local/Leave_one_out.csv","Local/Bootstrap.csv",
           "Share/Tables/14_Panel50_LM_QL.csv","Share/Tables/17_Batch_summary.csv","Share/Supplementary_Methods_EN.txt"))))
    }
    if(!nzchar(src3)&&dir.exists(home3)){
      dirs3 <- sort(list.dirs(home3,recursive=FALSE,full.names=TRUE),decreasing=TRUE)
      hs <- dirs3[vapply(dirs3,canRead,logical(1))]
      if(length(hs))src3 <- hs[1L]
    }
    refresh <- Sys.getenv("AD9_R3_REFIT","0")=="1"
    reuse <- !refresh && nzchar(src3)
    if(reuse){
      check(canRead(src3),"AD9_R3_RUN 不是已完成的 v3.1 运行目录。")
      note("Plot update from completed v3.1 analysis | ",src3)
      t3 <- file.path(src3,"Share","Tables");l3 <- file.path(src3,"Local")
      tab3 <- function(file,private=FALSE)read.csv(file.path(if(private)l3 else t3,paste0(file,".csv")),
          check.names=FALSE,na.strings="NA",fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE)
      chk <- tab3("Input_checksums")
      checksum <- unname(tools::md5sum(c(file.path(r1,req),cp)))
      check(identical(checksum,chk$md5),"R1 检查点与 v3.1 运行的输入不一致，请指定相符的目录。")
      files3 <- list.files(t3,pattern="^[A-Za-z0-9_]+[.]csv$",full.names=TRUE)
      check(length(files3)>=22L && all(file.copy(files3,td)),"复制结果表失败。")
      localfiles <- file.path(l3,c("Donor_data.csv","Eligible_pair_values.csv","Design_paired.csv",
        "Scores_and_logCPM_MIN20.csv","Design_MIN20.csv","Bootstrap.csv","Leave_one_out.csv"))
      check(all(file.exists(localfiles))&&all(file.copy(localfiles,priv)),"缺少 v3.1 本地复核文件。")
      fg <- c("NAMPT","KYNU");obs <- tab3("Donor_data",TRUE);deltas <- tab3("Leave_one_out",TRUE)
      who <- match(obs$subject_id,deltas$subject_id);loo <- as.matrix(deltas[,-(1:2)])
      check(!anyNA(who)&&!anyDuplicated(who)&&all(deltas$paired[who])&&sum(deltas$paired)==113L,"LOO 供体匹配失败。")
      B0 <- tab3("Bootstrap",TRUE);good <- B0$valid;boot <- as.matrix(B0[,-(1:2)])
      bs <- tab3("13_Resampling");baseline <- setNames(bs$estimate,bs$term)
      pop <- tab3("03_Donor_flow");gtab <- tab3("14_Panel50_LM_QL");selection <- tab3("05_All_state_selection")
      core <- tab3("04_Core4");state <- tab3("07_Gene_contexts");paired_summary <- tab3("08_Paired_summary")
      mixfit <- tab3("09_Composition");weight <- mixfit$reference_MG2_share[1];sens <- tab3("11_Context_and_batch")
      response <- as.matrix(obs[,paste0("Delta_",fg)])
      change <- as.matrix(obs[,paste0("Fixed_",fg)])-as.matrix(obs[,paste0("Observed_",fg)])
      colnames(response)<-colnames(change)<-fg
      rawCheckpoint <- readRDS(cp)
      check(identical(unname(rawCheckpoint$tag$inputs),frozen),"检查点版本不符。")
      showPair <- function(h){
        z <- d[d$MG0>=h & d$MG2>=h,]
        keyp <- c(paste0(z$subject_id,"@MG0"),paste0(z$subject_id,"@MG2"))
        tm <- read1(paste0("TMM_MIN",h),TRUE)
        nt <- tm$effective[match(keyp,tm$library)]
        yy <- rawCheckpoint$state_counts[genes,keyp,drop=FALSE]
        C <- t(sweep(yy,2,nt,"/"))*1e6
        L <- log2((C+2e6/mean(nt))/(1+4/mean(nt)))
        ii <- seq_len(nrow(z));jj <- ii+nrow(z)
        list(d=z,g=z$diagnosis,n=nrow(z),w=z$MG2/(z$MG0+z$MG2),L0=L[ii,],L2=L[jj,],
          c0=C[ii,],c2=C[jj,],pass=gtab$gene[gtab$group=="lateAD"&gtab$status=="ESTIMATED"])
      }
      p <- showPair(20);p50 <- showPair(50);n <- p$n;rm(rawCheckpoint)
      check(identical(p$d$subject_id,obs$subject_id)&&all(obs$diagnosis==p$g)&&
            max(abs(response-(p$L2[,fg]-p$L0[,fg])))<1e-7 && max(abs(obs$MG2_share-p$w))<1e-7,
            "状态、供体、表达值或顺序不匹配。")
      check(all(abs(baseline[paste0("Delta_",fg)]-state$beta[state$model=="MG2_minus_MG0"&state$group=="lateAD"])<1e-7),"效应对照失败。")
      methods0 <- readLines(file.path(src3,"Share","Supplementary_Methods_EN.txt"),encoding="UTF-8",warn=FALSE)
      srcQL <- grep("quasi-likelihood model to ",methods0,value=TRUE,fixed=TRUE)
      check(length(srcQL)==1L,"无法核实原分析 QL 背景基因数。")
      ql_count <- as.integer(gsub(",","",sub("^.*quasi-likelihood model to ([0-9,]+) genes.*$","\\1",srcQL)))
      check(is.finite(ql_count) && ql_count>=length(p$pass) && ql_count<=16228L,"QL 背景基因数无效。")
      vtxt0 <- grep("Analyses used R ",methods0,value=TRUE)
      check(length(vtxt0)==1,"无法确认原分析软件版本。")
      software <- sub("^.*Analyses used R ","Analyses used R ",vtxt0)
      oldsession <- file.path(src3,"Share","R_sessionInfo.txt")
      if(file.exists(oldsession))file.copy(oldsession,file.path(share,"Analysis_sessionInfo.txt"))
    } else {
      note("Full analysis from R1, with the v3.1 model definitions.")
    for(p in c("edgeR","limma","statmod")) check(requireNamespace(p,quietly=TRUE),"缺少 R 包 ",p,"。请先安装该包。")
    check(packageVersion("edgeR")>="4.2.0","本脚本使用 edgeR v4 的非 legacy QL 拟合。")
    if(all(c("Var1","Var2","Freq")%in%names(bf))){
      check(!anyDuplicated(bf[,c("Var1","Var2")]) && setequal(bf$Var1,ids) && all(bf$Var1==bf$subject_id),
            "批次长表供体不匹配。")
      B <- as.matrix(xtabs(Freq~Var1+Var2,bf))[ids,,drop=FALSE]
      class(B) <- c("matrix","array")
    }else{
      check(!anyDuplicated(bf$subject_id)&&setequal(ids,bf$subject_id),"批次宽表供体不匹配。")
      B <- as.matrix(bf[match(ids,bf$subject_id),setdiff(names(bf),"subject_id"),drop=FALSE]);rownames(B) <- ids
    }
    B <- B[,order(colnames(B),method="radix"),drop=FALSE]
    check(ncol(B)==15 && all(B>=0) && max(abs(rowSums(B)-1))<1e-7 && all(rowSums(B>0)==d$n_batches) &&
          max(abs(B*d$All-round(B*d$All)))<1e-5,"批次占比不一致。")
    note("Checking the R1 integer-count checkpoint and all 3,934 state libraries")
    obj <- readRDS(cp)
    check(identical(unname(obj$tag$inputs),frozen) && identical(obj$tag$algorithm,"AD9_raw_aggregate_v1") &&
          identical(obj$tag$genes,panel),"RDS 输入或聚合算法不匹配。")
    y <- obj$state_counts
    check(identical(dim(y),c(16228L,3934L)) && is.integer(y) && min(y)>=0L && !anyDuplicated(rownames(y)) &&
          identical(colnames(y),obj$tag$keys) && identical(colnames(y),libs$key) && !anyDuplicated(libs$key) &&
          identical(paste(libs$subject_id,libs$state,sep="@"),libs$key) && sum(y)==sum(obj$cell_lib) &&
          all(libs$diagnosis==as.character(d$diagnosis[match(libs$subject_id,ids)])),"计数、样本索引或分组不一致。")
    states <- paste0("MG",c(0:8,10:12))
    check(setequal(libs$state,states) && all(as.matrix(d[,states])==xtabs(nuclei~subject_id+state,libs)[ids,states]) &&
          all(d$All==rowSums(d[,states])),"状态核数核对失败。")
    cnt <- matrix(0L,nrow(y),length(ids),dimnames=list(rownames(y),ids))
    for(s in states){
      ii <- which(libs$state==s); jj <- match(libs$subject_id[ii],ids)
      cnt[,jj] <- cnt[,jj,drop=FALSE]+y[,ii,drop=FALSE]
    }
    check(all(rowSums(cnt)==rowSums(y)) && identical(setdiff(panel,rownames(cnt)),"CTSD"),"供体聚合不守恒。")
    Ystate <- y;rm(obj,y);invisible(gc())
    put(man,"R1_source_fingerprints");put(br,"R1_branch_membership")
    put(data.frame(input=c(req,basename(cp)),md5=unname(tools::md5sum(c(file.path(r1,req),cp)))),"Input_checksums")
    # 批次按供体各批次核数占比入模，省略总占比最大的批次。设计矩阵不按结果筛选协变量。
    design <- function(dd,bb,batch=TRUE,depth=FALSE,logpmi=FALSE){
      x <- cbind(Intercept=1,earlyAD=as.numeric(dd$diagnosis=="earlyAD"),lateAD=as.numeric(dd$diagnosis=="lateAD"),
                 age10=(dd$age-85)/10,Male=as.numeric(dd$sex=="Male"),PMI=if(logpmi)log1p(dd$pmi) else dd$pmi)
      if(batch){
        bb <- bb[,colSums(bb)>0,drop=FALSE]; ref <- which.max(colSums(bb))
        x <- cbind(x,bb[,-ref,drop=FALSE]);attr(x,"ref")<-colnames(bb)[ref]
      }
      if(depth)x <- cbind(x,log2Nuclei=log2(dd$All))
      check(qr(x)$rank==ncol(x),"设计不可识别。")
      x
    }
    make_set <- function(h){
      take <- which(d$All>=h); dd <- d[take,];bb <- B[take,,drop=FALSE];yy <- cnt[,take,drop=FALSE]
      g <- dd$diagnosis
      check(all(as.numeric(table(g))==if(h==20)c(194,122,62) else c(174,110,57)),"MIN",h," 供体数异常。")
      x <- design(dd,bb); rr <- ranks[ranks$subset=="All" & ranks$min_nuclei==h,]
      check(nrow(rr)==1 && rr$rank_with_batch==ncol(x) && rr$ref_batch==attr(x,"ref"),"批次设计与 Result 1 不一致。")
      note("MIN",h," | n=",nrow(dd)," | design rank ",qr(x)$rank," | TMM on ",nrow(yy)," genes")
      lib <- colSums(yy);nf <- edgeR::calcNormFactors(yy,method="TMM");eff <- lib*nf
      orig <- read1(paste0("TMM_MIN",h),TRUE);orig <- orig[orig$subset=="All",]
      check(!anyDuplicated(orig$library)&&setequal(orig$library,colnames(yy)),"TMM 文库不匹配。")
      orig <- orig[match(colnames(yy),orig$library),]
      check(all(lib==orig$total)&& max(abs(nf-orig$factor))<1e-6 && max(abs(eff/orig$effective-1))<1e-6,
             "TMM 重算与 Result 1 不一致。请核对 edgeR 版本及输入。")
      passed <- edgeR::filterByExpr(yy,group=g,lib.size=eff,min.count=10,min.total.count=15,large.n=10,min.prop=0.7)
      ix <- match(panel,rownames(yy)); ff <- fil[fil$scope=="All" & fil$min_nuclei==h,]
      check(identical(ff$gene,panel)&&identical(unname(passed[ix]),ff$pass) &&
           all(rowSums(yy)[ix[!is.na(ix)]]==ff$total_count[!is.na(ix)]) &&
           all(genes%in%panel[ff$pass%in%TRUE]),"与 Result 1 的筛选结果不符。")
      active <- panel[ff$pass%in%TRUE]
      logcpm <- t(edgeR::cpm(yy[active,,drop=FALSE],lib.size=eff,log=TRUE,prior.count=2))
      check(identical(rownames(logcpm),dd$subject_id) && all(is.finite(logcpm)),"表达矩阵索引错误。")
      put(data.frame(subject_id=dd$subject_id,x,check.names=FALSE),paste0("Design_MIN",h),priv)
      list(h=h,d=dd,b=bb,x=x,lib=lib,nf=nf,eff=eff,log=logcpm,g=g,keep=passed,ff=ff,active=active,
           take=take,err=max(abs(nf-orig$factor)))
    }
    a <- make_set(20L); b <- make_set(50L)
    # 非 AD 参考尺度。先计算同一组 nonAD 单基因 z，M3 再除以其 nonAD 参考标准差。
    reference <- function(Y,g){
      r <- Y[g=="nonAD",genes,drop=FALSE]; mu <- colMeans(r); s <- apply(r,2,sd)
      check(all(s>0) && all(is.finite(s)),"nonAD 参考方差异常。")
      m <- rowMeans(sweep(sweep(r[,members$M3,drop=FALSE],2,mu[members$M3]),2,s[members$M3],"/"))
      check(sd(m)>0,"M3 参考方差为零。")
      list(mu=mu,sd=s,m3center=mean(m),m3sd=sd(m),n=nrow(r))
    }
    score <- function(Y,ref=NULL){
      z <- Y[,genes,drop=FALSE]
      if(!is.null(ref)) z <- sweep(sweep(z,2,ref$mu),2,ref$sd,"/")
      m <- rowMeans(z[,members$M3,drop=FALSE])
      if(!is.null(ref))m <- (m-ref$m3center)/ref$m3sd
      cbind(M3=m,M4=z[,"QPRT"],M1=z[,"NAMPT"],D34=m-z[,"QPRT"],D14=z[,"NAMPT"]-z[,"QPRT"])
    }
    ref <- reference(a$log,a$g); ref50 <- reference(b$log,b$g)
    saveRDS(list(reference=ref,members=members,normalization="TMM log2 CPM prior.count 2",group="nonAD",min_nuclei=20,
            source_hashes=frozen),file.path(priv,"Frozen_reference.rds"))
    ref_table <- function(rr,h)data.frame(reference=h,n_nonAD=rr$n,variable=c(genes,"Mean_z_KYNU_HAAO"),
                        center=c(rr$mu,rr$m3center),sd=c(rr$sd,rr$m3sd),row.names=NULL)
    put(rbind(ref_table(ref,"MIN20"),ref_table(ref50,"MIN50_sensitivity")),"Reference_parameters")
    ya <- score(a$log,ref);yb <- score(b$log,ref)
    check(max(abs(colMeans(ya[a$g=="nonAD",1:3])))<1e-8 && max(abs(apply(ya[a$g=="nonAD",1:3],2,sd)-1))<1e-8,
          "nonAD 参考标准化核对失败。")
    for(s0 in list(a,b))put(data.frame(subject_id=s0$d$subject_id,diagnosis=s0$g,
              nuclei=s0$d$All,effective_library=s0$eff,score(s0$log,ref),s0$log,check.names=FALSE),
              paste0("Scores_and_logCPM_MIN",s0$h),priv)
    # 一次 QR 分解，逐对比使用 HC3 sandwich。对比在单个供体内构造，以保留两项的协方差。
    fit_hc <- function(X,Y){
      fit <- lm.fit(X,Y); n <- nrow(X); k <- ncol(X)
      check(fit$rank==k,"模型秩不足。")
      A <- solve(crossprod(X),t(X)); h <- colSums(t(X)*A)
      check(max(h)<1-1e-7,"HC3 leverage = 1")
      e <- fit$residuals/(1-h);df <- n-k; cv <- qt(.975,df)
      bind(lapply(c("lateAD","earlyAD"),function(i){
        coef <- fit$coefficients[i,]; se <- sqrt(colSums((e*A[i,])^2))
        check(all(is.finite(se) & se>0),"标准误计算失败。")
        data.frame(group=i,vs="nonAD",term=colnames(Y),n=n,df=df,beta=unname(coef),se=unname(se),
                   lo=unname(coef-cv*se),hi=unname(coef+cv*se),p=unname(2*pt(-abs(coef/se),df)),row.names=NULL)
      }))
    }
    # Freeze context definitions before fitting any state-specific associations.
    proxies <- c(Inflammatory="MG10",Antiviral="MG11",Phagocytic="MG5")
    fg <- c("NAMPT","KYNU")
    files <- c(file.path(root,"01_Stage0_Audit",man$file[2]),
        file.path(root,"06_Stage0_1_3_2_Final_Closure","tables",man$file[c(3,7)]))
    check(all(file.exists(files)),"缺少输入 ",paste(files[!file.exists(files)],collapse=", "))
    check(identical(unname(tools::md5sum(files)),frozen[c(2,3,7)]),"原始标注或元数据不是既定版本。")
    meta <- readRDS(files[1])
    cmap <- read.csv(files[2],fileEncoding="UTF-8-BOM")
    cmap <- cmap[cmap$brain_region=="PFC" & toupper(cmap$subject_valid)=="TRUE",]
    jj <- match(cmap$cell_id,rownames(meta))
    check(!anyNA(jj)&&!anyDuplicated(jj)&&all(meta$subject[jj]==cmap$subject_id),"核身份不符。")
    mm <- data.frame(id=cmap$subject_id,state=paste0("MG",cmap$official_microglia_cluster),batch=as.character(meta$batch[jj]))
    rm(meta,cmap)
    bmat <- function(st){
      u <- mm[mm$state%in%st,]
      t0 <- table(factor(u$id,levels=ids),factor(u$batch,levels=colnames(B)))
      matrix(as.numeric(t0),nrow=length(ids),dimnames=list(ids,colnames(B)))
    }
    check(max(abs(bmat(states)-B*d$All))<1e-5,"总批次错误。")
    b0 <- bmat("MG0");b2 <- bmat("MG2")
    check(all(rowSums(b0)==d$MG0), "MG0 核数不一致")
    check(all(rowSums(b2)==d$MG2), "MG2 核数不一致")
    mk <- read.csv(files[3],fileEncoding="UTF-8-BOM")
    # First 30 unique measured non-panel markers per published state, source order.
    sets <- lapply(proxies,function(g)head(intersect(setdiff(mk$gene[mk$microgliaState==g],panel),rownames(cnt)),30L))
    check(all(lengths(sets)==30)&!any(unlist(sets)%in%panel),"背景标志基因不匹配。")
    put(bind(lapply(names(sets),function(k)data.frame(proxy=k,state=proxies[[k]],index=1:30,gene=sets[[k]]))),"Background_sets")
    getpair <- function(h){
      ind <- which(d$MG0>=h & d$MG2>=h)
      dd <- d[ind,]; nn <- length(ind);g <- dd$diagnosis
      key2 <- c(paste0(ids[ind],"@MG0"),paste0(ids[ind],"@MG2"))
      y2 <- Ystate[,key2,drop=FALSE]; lib <- colSums(y2)
      nf <- edgeR::calcNormFactors(y2,method="TMM");eff <- lib*nf
      pre <- read1(paste0("TMM_MIN",h),TRUE);pre <- pre[match(key2,pre$library),]
      check(all(lib==pre$total)&&max(abs(nf-pre$factor))<1e-6,"配对 TMM 错误。")
      F0 <- function(ix,st){
        z <- edgeR::filterByExpr(y2[,ix],group=g,lib.size=eff[ix],min.count=10,min.total.count=15,large.n=10,min.prop=.7)
        f <- subset(fil,min_nuclei==h & scope==st)
        check(identical(f$gene,panel) && identical(unname(z[match(panel,rownames(y2))]),f$pass),"配对筛选不匹配。")
        z
      }
      i <- seq_len(nn);j <- i+nn
      ok0 <- F0(i,"Paired_MG0");ok2 <- F0(j,"Paired_MG2");ok <- ok0 & ok2
      pass <- intersect(panel,rownames(y2)[ok])
      check(setequal(intersect(pass,c(genes,"KMO")),fg),"锁定候选改变。")
      vv <- unique(c(setdiff(panel,"CTSD"),unlist(sets)))
      logy <- t(edgeR::cpm(y2[vv,],lib.size=eff,log=TRUE,prior.count=2))
      lin <- t(edgeR::cpm(y2[vv,],lib.size=eff,log=FALSE))
      L0 <- logy[i,];L2 <- logy[j,]
      v <- read1(paste0('Fig1E_nonAD_paired_MIN',h),TRUE)
      k <- cbind(match(v$subject_id,dd$subject_id),match(v$gene,vv))
      check(nrow(v)==sum(g=="nonAD")*5 && max(abs(L0[k]-v$MG0),abs(L2[k]-v$MG2))<1e-7,"与 Figure 1F 不一致。")
      bb <- (b0+b2)[ind,,drop=FALSE]; bb <- bb/rowSums(bb)
      X <- design(dd,bb)
      z <- subset(ranks,subset=="MG0_MG2_paired"&min_nuclei==h)
      check(nrow(X)==z$n && ncol(X)==z$rank_with_batch && sum(rowSums(bb>0)>1)==z$multi_batch,"配对设计不一致。")
      note('Paired MIN',h,' | n=',nn,' | max leverage ',round(max(hat(X)),4),' | QL background ',sum(ok),' | panel ',length(pass))
      list(h=h,d=dd,ind=ind,n=nn,g=g,bb=bb,x=X,lib=lib,nf=nf,eff=eff,y=y2,keep=ok,pass=pass,
        L0=L0,L2=L2,c0=lin[i,],c2=lin[j,],w=dd$MG2/(dd$MG0+dd$MG2))
    }
    p20 <- getpair(20);p50 <- getpair(50)
    rm(Ystate);invisible(gc())
    # Count-model check restricted to the same dual-state expression background as the LM panel.
    pairedQL <- function(p){
      n <- p$n; X <- design(p$d,B[p$ind,,drop=FALSE])
      D <- rbind(diag(n),diag(n))
      colnames(D) <- sprintf("donor%03d",seq_len(n))
      Q <- cbind(D,rbind(0*X,X))
      check(qr(Q)$rank==ncol(Q)&&nrow(Q)-ncol(Q)==94,"QL 设计错误。")
      dat <- edgeR::DGEList(p$y[p$keep,,drop=FALSE],lib.size=p$lib,norm.factors=p$nf)
      note("Paired edgeR QL with donor fixed effects and state-by-covariate terms")
      fit <- edgeR::glmQLFit(dat,design=Q,robust=TRUE,legacy=FALSE)
      bind(lapply(c("lateAD","earlyAD"),function(g){
        t0 <- edgeR::glmQLFTest(fit,coef=match(g,colnames(Q)))$table
        k <- match(p$pass,rownames(t0))
        check(!anyNA(k)&&all(is.finite(t0$PValue[k])),"QL 单基因校验失败。")
        data.frame(group=g,gene=p$pass,QL_logFC=t0$logFC[k],QL_F=t0$F[k],QL_p=t0$PValue[k])
      }))
    }
    p <- p20; n <- p$n
    who <- match(p$d$subject_id,a$d$subject_id)
    xp <- design(p$d,B[p$ind,,drop=FALSE])
    check(!anyNA(who)&&n==113 && ncol(xp)==19 && max(hat(xp))<.99 && p50$n==18,"配对设计核查失败。")
    check(all(edgeR::filterByExpr(cnt[,p$ind],group=p$g,lib.size=a$eff[who])[genes]),"入选供体聚合分支不合格。")
    put(data.frame(subject_id=p$d$subject_id,xp,check.names=FALSE),"Design_paired",priv)
    put(fil[fil$scope!="All",],"01_State_expression")
    gates$inference <- ifelse(!gates$expression_eligible,"NOT_ESTIMABLE",ifelse(gates$threshold==20,"REPRODUCED_R2","OUT_OF_SCOPE_R3"))
    put(gates,"02_Expression_gates")
    pop <- data.frame(group=dx,PFC=as.vector(table(d$diagnosis)),All20=as.vector(table(a$g)),
            Pair20=as.vector(table(p$g)),All50=as.vector(table(b$g)),Pair50=as.vector(table(p50$g)))
    pop$pair_per_PFC <- pop$Pair20/pop$PFC;pop$pair_per_All20 <- pop$Pair20/pop$All20
    pop$pair50_per_20 <- pop$Pair50/pop$Pair20
    put(pop,"03_Donor_flow")
    # Directly reproduce the prespecified four-slot family. No imputed interaction estimates.
    allfit <- fit_hc(a$x,ya)
    core <- data.frame(term=testID,comparison="lateAD vs nonAD",status=c(rep("ESTIMATED",2),rep("NOT_ESTIMABLE",2)),
       reason=gates$failed[gates$threshold==20],allfit[match(testID,allfit$term),c("n","beta","se","lo","hi","p")],row.names=NULL)
    core$q <- adj(core$p,4);core$holm <- adj(core$p,4,"holm")
    check(all(is.na(core$beta[3:4]))&&all(is.na(core$q[3:4]))&&all(core$q[1:2]==1)&&
        max(abs(core$beta[1:2]-c(-.211686212585756,-.0325505959765777)))<1e-7,"与 Result 2 核心对比不一致。")
    r2 <- Sys.getenv("AD9_R2_RUN","")
    if(nzchar(r2)){
      c2 <- read.csv(file.path(r2,"Share/Tables/01_Core4.csv"))
      check(identical(c2$term,testID)&&all(vapply(c('beta','se','lo','hi','p','q','holm'),
        function(g)isTRUE(all.equal(c2[[g]],core[[g]],tolerance=1e-7)),logical(1))),"R2 复核失败。")
      ref2 <- readRDS(file.path(r2,"Local/Reference_for_R3.rds"))
      check(isTRUE(all.equal(ref2$reference,ref,tolerance=1e-7))&&identical(ref2$members,members),"R2 参考标尺不符。")
    }
    put(core,"04_Core4")
    tag <- function(tab,s) data.frame(model=s,tab,row.names=NULL)
    selected <- fit_hc(xp,ya[who,,drop=FALSE])
    selection <- rbind(tag(allfit,"All_eligible"),tag(selected,"Paired_subset"))
    put(selection,"05_All_state_selection")
    # For MG2 vs MG0 use the same person-specific PFC batch fractions as in Result 2.
    # Only use eligible genes. A KYNU-only result is never treated as M3.
    delta <- p$L2[,p$pass]-p$L0[,p$pass]
    lc <- fit_hc(xp,delta)
    gtab <- data.frame(group=rep(c("lateAD","earlyAD"),each=50),gene=rep(panel,2),
      status=ifelse(!panel%in%rownames(cnt),"ABSENT",ifelse(panel%in%p$pass,"ESTIMATED","LOW_EXPRESSION")))
    k <- match(paste(gtab$group,gtab$gene),paste(lc$group,lc$term))
    gtab <- data.frame(gtab,lc[k,c("n","df","beta","se","lo","hi","p")],row.names=NULL)
    gtab$q100 <- adj(gtab$p,100)
    single <- data.frame(group=rep(c("lateAD","earlyAD"),each=4),branch=rep(paste0("M",1:4),2),
                         status=rep(c("ESTIMATED","INELIGIBLE","INELIGIBLE","INELIGIBLE"),2))
    v <- subset(lc,term=="NAMPT")
    idx <- ifelse(single$branch=="M1",match(single$group,v$group),NA_integer_)
    for(z in c("beta","se","lo","hi"))single[[z]] <- v[[z]][idx]/ref$sd["NAMPT"]
    single$p <- v$p[idx];single$q8 <- adj(single$p,8)
    put(single,"06_Secondary_branch8")
    eligible <- fg
    K <- function(y) y[,eligible,drop=FALSE]
    response <- K(delta)
    state <- bind(list(tag(fit_hc(a$x,K(a$log)),"All_eligible"),
       tag(fit_hc(xp,K(a$log[who,])),"Paired_all"),tag(fit_hc(xp,K(p$L0)),"MG0"),
       tag(fit_hc(xp,K(p$L2)),"MG2"),tag(fit_hc(xp,response),"MG2_minus_MG0")))
    check(max(abs(subset(state,model=="MG2")$beta-subset(state,model=="MG0")$beta-
                     subset(state,model=="MG2_minus_MG0")$beta))<1e-8,"状态差分校验失败。")
    state$q100 <- ifelse(state$model=="MG2_minus_MG0",
      gtab$q100[match(paste(state$group,state$term),paste(gtab$group,gtab$gene))],NA_real_)
    put(state,"07_Gene_contexts")
    stat <- function(z) unname(quantile(z,c(.25,.5,.75)))
    paired_summary <- bind(lapply(list(p,p50),function(u)bind(lapply(fg,function(g)
      bind(lapply(dx,function(k){
        ii <- u$g==k;v0 <- u$L0[ii,g];v2 <- u$L2[ii,g];dv <- v2-v0;qq <- stat(dv)
        data.frame(min_nuclei=u$h,group=k,gene=g,n=sum(ii),nuclei_MG0=sum(u$d$MG0[ii]),nuclei_MG2=sum(u$d$MG2[ii]),
         median_MG0=median(v0),median_MG2=median(v2),q1=qq[1],median=qq[2],q3=qq[3],higher_MG2=sum(dv>1e-8),
         lower_MG2=sum(dv< -1e-8),ties=sum(abs(dv)<=1e-8))
      }))))))
    put(paired_summary,"08_Paired_summary")
    # Reweight only the two observed states on the linear TMM CPM scale.
    # The offset reproduces edgeR prior.count=2 for the full set of 226 effective library sizes.
    weight <- mean(p$w[p$g=="nonAD"])
    avgl <- mean(p$eff)
    trans <- function(z)log2((z+2e6/avgl)/(1+4/avgl))
    check(max(abs(trans(K(p$c0))-K(p$L0)),abs(trans(K(p$c2))-K(p$L2)))<1e-7,"线性 CPM 与 logCPM 不一致。")
    mix <- function(w) trans(K(p$c0)*(1-w)+K(p$c2)*w)
    actual <- mix(p$w);fixed <- mix(weight);change <- fixed-actual
    mixfit <- bind(list(tag(fit_hc(xp,actual),"Observed_share"),tag(fit_hc(xp,fixed),"Fixed_nonAD"),
                       tag(fit_hc(xp,change),"Fixed_minus_observed")))
    mixfit$reference_MG2_share <- weight
    put(mixfit,"09_Composition")
    weights <- bind(lapply(dx,function(g){
      ii <- p$g==g;v <- p$w[ii]; q <- stat(v)
      data.frame(group=g,n=sum(ii),Q1=q[1],median=q[2],Q3=q[3],mean=mean(v),fixed_share=weight,
         median_pair_fraction_all=median((p$d$MG0[ii]+p$d$MG2[ii])/p$d$All[ii]))
    }))
    put(weights,"10_State_weights")
    # Separate one at a time. Additional analyses are sensitivities, not a search for smaller P values.
    activation <- sapply(sets,function(s)rowMeans(p$L2[,s,drop=FALSE]-p$L0[,s,drop=FALSE]))
    check(all(is.finite(activation))&&all(apply(activation,2,sd)>0),"背景评分失败。")
    adjmodels <- bind(lapply(names(sets),function(k)tag(fit_hc(cbind(xp,context=activation[,k]),response),k)))
    # A singleton paired-batch column creates one exact leverage of 1. For the paired-only
    # batch sensitivity remove its saturated row and redundant column, verifying both slopes.
    keep <- hat(p$x)<(1-1e-7)
    check(sum(!keep)==1L,"配对批次独占行数异常。")
    xkeep <- design(p$d[keep,],p$bb[keep,,drop=FALSE])
    alt <- fit_hc(xkeep,response[keep,])
    fullcoef <- lm.fit(p$x,response)$coefficients[c("lateAD","earlyAD"),]
    check(max(abs(as.vector(t(fullcoef))-alt$beta))<1e-7,"独占批次影响诊断系数。")
    one <- rowSums(p$bb>0)==1
    xone <- design(p$d[one,],p$bb[one,,drop=FALSE])
    withN <- cbind(xp,logMG0=log2(p$d$MG0),logMG2=log2(p$d$MG2))
    sens <- bind(list(tag(fit_hc(xp,response),"Base"),adjmodels,tag(alt,"Pair_batch"),
       tag(fit_hc(xone,response[one,]),"Single_batch"),
       tag(fit_hc(withN,response),"Yield"),tag(fit_hc(xp[,1:6],response),"No_batch")))
    put(sens,"11_Context_and_batch")
    designqc <- function(x,name) data.frame(model=name,rows=nrow(x),columns=ncol(x),rank=qr(x)$rank,
       df=nrow(x)-qr(x)$rank,max_hat=max(hat(x)),saturated=sum(hat(x)>1-1e-7))
    dq <- bind(list(designqc(a$x,"Pooled"),designqc(xp,"MIN20_all_batch"),designqc(p$x,"MIN20_pair_batch_unreduced"),
       designqc(xkeep,"MIN20_pair_batch_reduced"),designqc(xone,"Single_batch"),designqc(p50$x,"MIN50_pair_batch_descriptive")))
    put(dq,"12_Design_checks")
    taggene <- function(y,prefix){colnames(y) <- paste0(prefix,"_",colnames(y));y}
    put(data.frame(subject_id=p$d$subject_id,diagnosis=p$g,n0=p$d$MG0,n2=p$d$MG2,
       MG2_share=p$w,leverage=hat(xp),taggene(K(p$L0),"MG0"),taggene(K(p$L2),"MG2"),taggene(response,"Delta"),
       taggene(actual,"Observed"),taggene(fixed,"Fixed"),activation,check.names=TRUE),
       "Donor_data",priv)
    localdata <- data.frame(subject_id=p$d$subject_id,diagnosis=p$g,p$L0[,p$pass],p$L2[,p$pass],check.names=FALSE)
    colnames(localdata)[-(1:2)] <- c(paste0("MG0_",p$pass),paste0("MG2_",p$pass))
    put(localdata,"Eligible_pair_values",priv)
    # Joint bootstrap of the nested populations. Stratify by diagnosis and paired inclusion.
    # Project out nuisance columns, including those that become redundant in a resample.
    late <- function(X,Y){
      u <- lm.fit(X[,-(2:3),drop=FALSE],cbind(X[,2:3],Y))$residuals
      z <- lm.fit(u[,1:2],u[,-(1:2),drop=FALSE],tol=1e-8)
      if(z$rank<2 || min(colSums(u[,1:2]^2))<1e-8)return(rep(NA_real_,ncol(Y)))
      unname(z$coefficients[2,])
    }
    metric <- c("All_D34","All_D14","Selected_D34","Selected_D14","Selection_change_D34","Selection_change_D14",
      "Delta_NAMPT","Delta_KYNU","Delta_M1","Observed_NAMPT","Observed_KYNU","Fixed_NAMPT","Fixed_KYNU",
      "Reweight_change_NAMPT","Reweight_change_KYNU","Selection_change_NAMPT","Selection_change_KYNU")
    bp <- match(seq_len(nrow(a$x)),who)
    draw <- function(ii){
      A <- a$log[ii,genes,drop=FALSE]
      refs <- reference(A,a$g[ii])
      S <- score(A,refs)[,4:5]
      both <- cbind(S,K(A))
      m <- late(a$x[ii,,drop=FALSE],both)
      z <- !is.na(bp[ii]); jp <- bp[ii][z]
      newW <- mean(p$w[jp][p$g[jp]=="nonAD"])
      P <- cbind(both[z,],response[jp,],actual[jp,],mix(newW)[jp,])
      s <- late(xp[jp,,drop=FALSE],P)
      setNames(c(m[1:2],s[1:2],s[1:2]-m[1:2],s[5:6],s[5]/refs$sd["NAMPT"],s[7:10],
        s[9:10]-s[7:8],s[3:4]-m[3:4]),metric)
    }
    J <- seq_len(nrow(a$x));baseline <- draw(J)
    check(max(abs(baseline[c(1:4,7,8,9,10:15)]-c(core$beta[1:2],selected$beta[4:5],
          subset(state,model=="MG2_minus_MG0" & group=="lateAD")$beta,single$beta[1],
          subset(mixfit,group=="lateAD")$beta)))<1e-7,"重抽样初始值错误。")
    note("378 deletion refits and 5,000 joint donor bootstrap resamples")
    loo <- t(vapply(J,function(i)draw(J[-i]),baseline))
    check(all(is.finite(loo)),"逐人删除不完整。")
    strata <- split(J,interaction(a$g,!is.na(bp),drop=TRUE))
    R <- 5000L; set.seed(330031L,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
    boot <- t(vapply(seq_len(R),function(it){
      ii <- unlist(lapply(strata,function(u)u[sample.int(length(u),length(u),replace=TRUE)]),use.names=FALSE)
      draw(ii)
    },baseline))
    good <- complete.cases(boot)
    check(sum(good)>=.95*R,"有效 bootstrap 数不足。")
    put(data.frame(subject_id=a$d$subject_id,paired=!is.na(bp),loo),"Leave_one_out",priv)
    put(data.frame(replicate=seq_len(R),valid=good,boot),"Bootstrap",priv)
    bs <- bind(lapply(metric,function(v){
      x <- boot[good,v];l <- loo[,v]; lp <- l[who]
      data.frame(term=v,estimate=unname(baseline[v]),valid=length(x),requested=R,
        lo=unname(quantile(x,.025)),hi=unname(quantile(x,.975)),se=sd(x),
        loo_n=length(l),loo_min=min(l),loo_max=max(l),paired_loo_n=length(lp),
        paired_loo_min=min(lp),paired_loo_max=max(lp))
    }))
    put(bs,"13_Resampling")
    note("Valid draws ",sum(good),"/",R)
    qres <- pairedQL(p)
    ij <- match(paste(gtab$group,gtab$gene),paste(qres$group,qres$gene))
    check(identical(is.finite(gtab$p),!is.na(ij))&&sum(!is.na(ij))==36L,"QL 与 LM 比较范围不一致。")
    for(v in c("QL_logFC","QL_F","QL_p"))gtab[[v]] <- qres[[v]][ij]
    gtab$QL_q100 <- adj(gtab$QL_p,100)
    put(gtab,"14_Panel50_LM_QL")
    support <- function(bb,label){
      z <- data.frame(scope=label,batch_index=seq_len(ncol(bb)),all_n=colSums(bb>0),
             sapply(dx,function(g)colSums(bb[p$g==g,,drop=FALSE]>0)),row.names=NULL)
      z$all_groups <- apply(z[,dx],1,min)>0;z
    }
    bat <- rbind(support(B[p$ind,],"PFC"),support(p$bb,"MG0_MG2"))
    put(bat,"15_Batch_support")
    check(sum(p$d$MG0)==7551 && sum(p$d$MG2)==5268 && sum(p50$d$MG0+p50$d$MG2)==3372,"核计数错误。")
    note("Paired QL complete. Minimum gene q (LM, QL) ",min(gtab$q100,na.rm=TRUE),", ",min(gtab$QL_q100,na.rm=TRUE))
    # Two additional batch checks, explicitly exploratory. Distinguish all-state and paired batch support.
    bx <- B[p$ind,,drop=FALSE]
    any3 <- bat$all_groups[bat$scope=="PFC"]
    reach <- list(Single_PFC=rowSums(bx>0)==1L,Shared_batches=rowSums(bx[,!any3,drop=FALSE])<1e-7)
    extra <- bind(lapply(names(reach),function(k){
      ix <- reach[[k]]
      Z <- design(p$d[ix,],bx[ix,,drop=FALSE])
      z <- tag(fit_hc(Z,response[ix,]),k)
      z$p <- NULL;z$max_leverage <- max(hat(Z))
      z$nonAD <- sum(p$g[ix]=="nonAD");z$earlyAD <- sum(p$g[ix]=="earlyAD");z$lateAD <- sum(p$g[ix]=="lateAD")
      z
    }))
    put(extra,"16_Exploratory_batch_checks")
    # Verify all plotted eligibility counts independently of the inherited pass flags.
    for(pairset in list(p,p50))for(i in 1:2){
      Z <- fil[fil$min_nuclei==pairset$h&fil$scope==c("Paired_MG0","Paired_MG2")[i]&fil$feature_present,]
      ix <- seq_len(pairset$n)+(i-1)*pairset$n
      cp0 <- 1e7/median(pairset$eff[ix])
      nn <- min(table(pairset$g));req0 <- ceiling(if(nn>10) 10+.7*(nn-10) else nn)
      YY <- pairset$y[Z$gene,ix,drop=FALSE]
      cc0 <- sweep(YY,2,pairset$eff[ix],"/")*1e6
      check(max(abs(Z$cpm_cutoff-cp0))<1e-6&&all(Z$required_n==req0)&&all(rowSums(YY>0)==Z$detected)&&
          all(rowSums(cc0>=cp0)==Z$n_CPM_pass)&&all(rowSums(YY)==Z$total_count),"状态级表达筛选计数错误。")
    }
    check(identical(as.character(gtab$gene[gtab$status=="ABSENT"]),rep("CTSD",2))&&
      sum(is.finite(gtab$q100))==36L&&sum(is.finite(gtab$QL_q100))==36L,
      "面板结果与已核验版本不符，请先核对原始文件和 edgeR 版本。")
    check(sum(any3)==11L && sum(reach[[1]])==89L && sum(reach[[2]])==92L && all(good),"稳健性分析样本变化。")
    covQC <- data.frame(set=c("PFC","Paired"),n=c(nrow(bx),p$n),
      multi=c(sum(rowSums(bx>0)>1L),sum(rowSums(p$bb>0)>1L)),
      batch_n=c(sum(colSums(bx)>0),sum(colSums(p$bb)>0)),
      across_all_groups=c(sum(any3),sum(bat$all_groups[bat$scope=="MG0_MG2"])))
    put(covQC,"17_Batch_summary")
    software <- paste0("Analyses used R ",getRversion()," and edgeR ",packageVersion("edgeR"),".")
    }
    nq <- c(sum(gtab$q100<.05,na.rm=TRUE),sum(gtab$QL_q100<.05,na.rm=TRUE))
    panelCaption <- if(sum(nq)==0L)"No comparison reached BH q < 0.05 in either model." else
      sprintf("Comparisons with BH q < 0.05 in LM and QL numbered %d and %d.",nq[1],nq[2])
    panelFinding <- if(sum(nq)==0L)"none showed a diagnosis-by-state association at a 5% false discovery rate in either the linear or the count model" else
      sprintf("%d linear and %d count model comparisons met the 5%% false discovery rate criterion",nq[1],nq[2])
    # ---- Figure 3 / Figure S3. All graphical elements are drawn from model output. ----
    W <- 510; fac <- 1
    ink <- "#132B3C"; subtle <- "#3F515D"; muted <- "#6A8190"; hair <- "#D2DEE3"
    teal <- "#00766F"; navy <- "#265D99"; rust <- "#BC5023"; purple <- "#774D86"
    wht <- "#FFFFFF"; gray <- "#F1F5F7"
    gcols <- setNames(c(navy,teal,rust),dx)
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
    above <- response>1e-8
    check(nrow(response)==113 && all(abs(response)>1e-8) && identical(colnames(response),fg),"配对差值或列名不匹配。")
    combos <- function(q)as.integer(c(sum(q[,1]&q[,2]),sum(q[,1]&!q[,2]),sum(!q[,1]&q[,2]),sum(!q[,1]&!q[,2])))
    jp <- bind(lapply(c(dx,"All"),function(g){
      qs <- above[p$g==g | g=="All",,drop=FALSE]
      data.frame(group=g,NAMPT_higher_in=rep(c("MG2","MG0"),each=2),KYNU_higher_in=rep(c("MG2","MG0"),2),
                 donors=combos(qs),denominator=nrow(qs),fraction=combos(qs)/nrow(qs))
    }))
    fl <- combos(above)
    check(sum(fl)==113L && all(colSums(above)==c(96,43)) && all(fl==c(36,60,7,10)),"方向汇总错误。")
    put(jp,"18_Joint_directions")
    cand <- fil[fil$scope!="All"&fil$min_nuclei==20&fil$gene%in%gl,]
    ratio <- lapply(1:2,function(j){
      raw <- if(j==1)p$c0 else p$c2
      f <- cand[cand$scope==c("Paired_MG0","Paired_MG2")[j],];f <- f[match(gl,f$gene),]
      z <- sweep(raw[,gl,drop=FALSE],2,f$cpm_cutoff,"/")
      check(all(colSums(z>=1)==f$n_CPM_pass)&&all(colSums(z>0)==f$detected)&&all(f$required_n==16L),"CPM 排位与筛选不一致。")
      apply(z,2,sort,decreasing=TRUE)
    })
    check(all(p$g==d$diagnosis[d$MG0>=20 & d$MG2>=20]) && sum(d$All>=20)==378,"供体顺序错误。")
    ss <- paired_summary[paired_summary$min_nuclei==20,]
    n50 <- p$d$MG0>=50 & p$d$MG2>=50
    check(sum(n50)==18&&sum(complete.cases(boot))==5000,"不完整的样本或重抽样。")
    keydot <- function(x,y,c,lab,s=6.3,fill=c){dot(x,y,1.95,fill,c,.75);tx(x+4.2,y,lab,s,ink)}
    vtxt <- function(x,y,s,sz=6.35,cl=subtle,face="plain")tx(x,y,s,sz,cl,face,"centre",90)
    qtick <- function(x,y,x2,y2=x,cl=light,lw=.6)ln(x,y,x2,y2,cl,lw)
    # Straight-sided donor-level plots, exact state thresholds and a shared paired order.
    p3a <- function(){
      headp("a","Paired coverage across the PFC")
      tx(0,16,"423 donors",6.55,ink,"bold");tx(41,16,"·",7,muted);tx(47,16,"378 with ≥20 microglial nuclei",6.4,subtle)
      X <- function(v)22+112*sqrt(v/225)
      Y <- function(v)109-82*sqrt(v/180)
      box((X(20)+X(225))/2,(Y(20)+Y(180))/2,X(225)-X(20),Y(20)-Y(180),"#EAF5F0")
      kk <- c(0,20,50,100,225);k2 <- c(0,20,50,100,169)
      ln(X(kk),27,X(kk),109,light,.5);ln(22,Y(k2),134,Y(k2),light,.5)
      ln(X(20),27,X(20),109,teal,.74,2);ln(22,Y(20),134,Y(20),teal,.74,2)
      xx <- d$MG0; yy <- d$MG2; ix <- xx>=20 & yy>=20
      dot(X(xx[!ix]),Y(yy[!ix]),1.25,alpha("#8D9EAB",.54),wht,.26)
      dot(X(xx[ix]),Y(yy[ix]),1.72,alpha(unname(gcols[as.character(d$diagnosis[ix])]),.88),wht,.41)
      ln(22,109,134,109,ax,.6);ln(22,27,22,109,ax,.6)
      mid(X(kk),115.8,kk,6,subtle);rt(18,Y(k2),k2,6,subtle)
      mid(78,126.5,"MG0 nuclei",6.45,ink);vtxt(3,69,"MG2 nuclei",6.45,ink)
      tx(145,32,"113 pairs",9.3,teal,"bold");tx(145,43,"≥20 nuclei",6.15,subtle);tx(145,51,"in each state",6.15,subtle)
      for(i in 1:3){
        y <- 65+12*(i-1);dot(147,y,1.94,gcols[i]);tx(152,y,dx[i],6.2,ink);rt(191,y,pop$Pair20[i],6.3,gcols[i],"bold")
      }
      dot(147,103,1.68,"#A1B1BB");tx(152,103,"Other donors",6.15,subtle)
      tx(145,115,"Square-root",5.95,subtle);tx(145,123,"axes",5.95,subtle)
    }
    p3b <- function(){
      headp("b","State-specific expression thresholds")
      keydot(206,4,neg,"MG0");keydot(245,4,pos,"MG2")
      tx(0,16,"A gene needs ≥16 donors at or above the CPM cutoff in each state.",6.35,subtle)
      Y <- function(v)89-log2(1+v)*13.35
      vtxt(3,62,"CPM / cutoff",6.3)
      rt(18,Y(c(0,1,3,7,15)),c(0,1,3,7,15),6.0,subtle)
      for(j in 1:4){
        x <- 23+(j-1)*64.6;X <- function(u)x+(u-1)*56/112
        mid(x+28,28,gl[j],7.25,if(j<=2)teal else ink,"bold.italic")
        box((x+X(16))/2,62.3,X(16)-x,53.4,"#F1F5F7")
        ln(x,Y(c(0,3,7,15)),x+56,Y(c(0,3,7,15)),light,.58)
        ln(X(16),Y(15),X(16),89,ax,.83,2)
        ln(x,Y(1),x+56,Y(1),ink,.69,2)
        for(i in 1:2){
          z <- ratio[[i]][,j]; cl <- c(neg,pos)[i]
          curve(X(1:113),Y(z),cl,1.19)
          dot(X(16),Y(z[16]),1.73,cl,wht,.47)
          mid(x+28+(i-1.5)*24,108,sum(z>=1),7.0,cl,"bold")
        }
        mid(X(c(16,113)),95.8,c(16,113),5.95,subtle)
      }
      tx(0,108,"At ≥1×",6.05,subtle,"bold")
      tx(0,120,"Curves rank donors separately. Dots mark rank 16.",6.1,subtle)
      tx(0,129,"QPRT failed in both states. I34 and I14 were not estimable.",6.2,ink,"bold")
    }
    p3c <- function(){
      headp("c","Paired expression and state composition in 113 donors")
      keydot(354,4,pos,"Higher in MG2");keydot(425,4,neg,"Higher in MG0")
      tx(0,16,"Each column follows one donor. Within each group, donors are ordered by their NAMPT difference.",6.45,subtle)
      left <- 47; step <- (497-left-12)/113
      for(i in 1:3){
        or <- which(p$g==dx[i]);or <- or[order(-response[or,1],seq_along(or))]
        nn <- length(or); w <- nn*step; xs <- left+(seq_len(nn)-.5)*step
        ln(left,26,left+w,26,gcols[i],1.58)
        mid(left+w/2,33,paste0(dx[i],"   n = ",nn),6.85,gcols[i],"bold")
        for(j in 1:2){
          vals <- response[or,j];base <- if(j==1)83 else 117
          Y <- function(v)base-v*10
          ys <- if(j==1)c(0,1,2,3) else c(-2,-1,0,1)
          ln(left,Y(ys),left+w,Y(ys),light,.59)
          if(i==1){
            tx(0,if(j==1)65 else 119,fg[j],7.1,ink,"bold.italic")
            tx(0,if(j==1)75 else 129,"Δ log₂ CPM",5.94,subtle)
            rt(43,Y(ys),znum(ys,0),6,subtle)
          }
          box(xs,(Y(vals)+base)/2,step*.87,abs(vals)*10,ifelse(vals>0,pos,neg))
          ln(left,base,left+w,base,"#557483",.64)
          lab <- paste0(sum(vals>0),"/",nn,"   ·   ",signedN(median(vals)))
          mid(left+w/2,if(j==1)43 else 100,lab,6.22,ink,"bold")
        }
        # Linear fraction within MG0 and MG2. The light block is the complement.
        v <- p$w[or]; box(xs,152,step*.87,17,"#E0E7EB")
        box(xs,160.5-8.5*v,step*.87,17*v,"#476F86")
        ln(left,160.5-17*weight,left+w,160.5-17*weight,ink,.71,2)
        left <- left+w+6
      }
      tx(0,148,"MG2 share",6.28,ink,"bold");tx(0,157,"0–100%",5.95,subtle)
      tx(0,170,"Above each track, donors with MG2 > MG0 / total and median Δ (MG2 − MG0).",6.13,subtle)
      rt(497,170,paste0("Dashed line, nonAD mean (",pct(weight),")."),6.13,subtle)
    }
    p3d <- function(){
      headp("d","Joint expression directions")
      tx(0,16,"State with higher expression",6.22,subtle)
      mid(c(25,109),28,fg,7.15,ink,"bold.italic")
      # Each band's thickness equals the same number of donors at both ends.
      u <- 71/n;start <- 37;gap <- 6
      a1 <- c(start,start+u*fl[1],start+u*sum(fl[1:2])+gap,start+u*sum(fl[1:3])+gap)
      a2 <- c(start,start+u*sum(fl[c(1,3)])+gap,start+u*fl[1],start+u*sum(fl[1:3])+gap)
      t <- seq(0,1,length.out=120);smooth <- t*t*(3-2*t);x <- 28+78*t
      for(i in c(1,2,4,3)){
        yt <- a1[i]+(a2[i]-a1[i])*smooth
        poly(c(x,rev(x)),c(yt,rev(yt+u*fl[i])),alpha(if(i<=2)pos else neg,.57),wht,.54)
      }
      for(j in 1:2){
        n1 <- sum(above[,j]); n0 <- n-n1
        yc <- start+c(n1*u/2,n1*u+gap+n0*u/2); xx <- c(26,108)[j]
        box(xx,yc,4,c(n1,n0)*u,c(pos,neg))
        if(j==1){
          rt(21,yc-3.9,c("MG2","MG0"),6.05,c(pos,neg),"bold")
          rt(21,yc+3.6,c(n1,n0),6.6,ink,"bold")
        }else{
          tx(113,yc-3.9,c("MG2","MG0"),6.05,c(pos,neg),"bold")
          tx(113,yc+3.6,c(n1,n0),6.6,ink,"bold")
        }
      }
      yt <- a1+(a2-a1)*.028+u*fl/2
      for(i in 1:4){
        ii <- if(i==3)104 else 36;yy <- if(i==3)a2[3]+u*fl[3]/2 else yt[i]
        dot(ii,yy,4.45,wht);mid(ii,yy,fl[i],6.1,ink,"bold")
      }
      tx(0,125,paste0(fl[2]," donors had higher NAMPT in MG2"),6.1,ink,"bold")
      tx(0,134,"and higher KYNU in MG0.",6.1,ink,"bold")
    }
    p3e <- function(){
      headp("e","Adjusted diagnosis contrasts")
      tx(0,16,"lateAD vs nonAD   ·   log₂ CPM, 95% CI",6.2,subtle)
      keydot(28,27,geneCol[1],"NAMPT");keydot(80,27,geneCol[2],"KYNU",fill=wht)
      y <- function(z)67-28*z
      xs <- seq(28,158,length.out=5)
      box(xs[5],66,29,67,"#EDF5F3")
      tk <- c(-1,-.5,0,.5,1);ln(13,y(tk),172,y(tk),hair,.55)
      ln(13,y(0),172,y(0),muted,.91,2)
      rt(11,y(tk),znum(tk,1),5.9,subtle)
      for(j in 1:2){
        q <- state[state$group=="lateAD"&state$term==fg[j],];cc <- geneCol[j]
        X <- xs+(j-1.5)*9.5
        ln(X,y(q$lo),X,y(q$hi),cc,1)
        for(gg in list(q$lo,q$hi))ln(X-2.5,y(gg),X+2.5,y(gg),cc,1)
        dot(X,y(q$beta),2.28,if(j==1)cc else wht,cc,.99)
        mid(xs,117+j*9,znum(q$beta),6.13,cc,"bold")
      }
      mid(xs,105,c("All","All","MG0","MG2","MG2–MG0"),6.1,ink,"bold")
      mid(xs,114,c(378,113,113,113,113),5.99,subtle)
      tx(0,114,"n",6.1,subtle,"italic")
      dot(4,126,1.72,geneCol[1]);dot(4,135,1.72,wht,geneCol[2],.85)
    }
    p3f <- function(){
      headp("f","Fixing the MG2 fraction")
      tx(0,16,"Fixed minus observed log₂ CPM",6.23,subtle)
      X <- function(v)21+v*154;Y <- function(v)59-47*v
      tk <- seq(.2,.8,by=.2)
      ln(X(tk),29,X(tk),90,light,.58);ln(20,Y(c(-.5,.5)),145,Y(c(-.5,.5)),light,.58)
      ln(X(weight),29,X(weight),90,muted,.82,2)
      ln(20,Y(0),145,Y(0),muted,.79,2)
      rt(16,Y(c(-.5,0,.5)),znum(c(-.5,0,.5),1),6.05,subtle)
      mid(X(tk),96,paste0(round(100*tk),"%"),5.95,subtle)
      mid(82,105,"Observed MG2 share",6.15,ink)
      tx(0,115,"lateAD vs nonAD   ·   Estimate [95% CI]",6.0,subtle,"bold")
      for(j in 1:2){
        cc <- geneCol[j]
        dot(X(p$w),Y(change[,j]),1.32,if(j==1)alpha(cc,.69) else alpha(wht,.60),if(j==1)wht else alpha(cc,.84),if(j==1).22 else .68)
        z <- mixfit[mixfit$model=="Fixed_minus_observed"&mixfit$group=="lateAD"&mixfit$term==fg[j],]
        yy <- 115+10*j
        dot(3,yy,1.81,if(j==1)cc else wht,cc,.8);tx(9,yy,fg[j],6.3,cc,"bold.italic")
        rt(146,yy,paste(signedN(z$beta,3),ci(z$lo,z$hi,3)),6.1,ink)
      }
      tx(X(weight)+3,29,pct(weight),6.0,subtle)
    }
    # Bootstrap contours enclose the indicated mass of the smoothed joint distributions.
    # Both coordinates are from the SAME stratified donor resample.
    isos <- lapply(c("D34","D14"),function(g) {
      xx <- boot[good,paste0("All_",g)]
      yy <- boot[good,paste0("Selected_",g)]
      u <- seq(-2.3,2.3,length.out=163)
      kernel <- function(z) {
        h <- stats::bw.nrd0(z)*1.25
        mat <- outer(u,z,"-")/h
        exp(-.5*(mat^2))/h
      }
      zz <- tcrossprod(kernel(xx),kernel(yy))
      down <- sort(as.vector(zz),decreasing=TRUE); M <- cumsum(down)/sum(down)
      lev <- vapply(c(.95,.80,.50,.20),function(v)down[which(M>=v)[1]],0)
      lapply(lev,function(v) grDevices::contourLines(u,u,zz,levels=v))
    })
    s3a <- function(){
      headp("a","All-state estimates before and after selection")
      tx(0,16,"lateAD vs nonAD   ·   5,000 linked bootstrap estimates",6.35,subtle)
      for(j in 1:2){
        term0 <- c("D34","D14")[j];cl <- dcols[j]
        z <- selection[selection$group=="lateAD"&selection$term==term0,]
        L <- 26+113*(j-1)
        X <- function(v)L+44+v*26; Y <- function(v)71-26*v
        tk <- -1:1;mid(L+44,27,term0,7.2,cl,"bold")
        ln(X(tk),34,X(tk),108,light,.59)
        ln(L,Y(tk),L+88,Y(tk),light,.59)
        ln(L,Y(0),L+88,Y(0),ax,.66);ln(X(0),34,X(0),108,ax,.66)
        ln(L,108,L+88,108,ax,.55);ln(L,34,L,108,ax,.55)
        for(m in 1:4)for(a0 in isos[[j]][[m]]){
          check(all(X(a0$x)>L & X(a0$x)<L+88)& all(Y(a0$y)>34&Y(a0$y)<108),"等高线超出坐标范围。")
          poly(X(a0$x),Y(a0$y),alpha(cl,c(.095,.22,.36,.7)[m]),alpha(cl,.87),.6)
        }
        ln(X(-1.42),Y(-1.42),X(1.42),Y(1.42),ink,.67,2)
        diamond(X(z$beta[1]),Y(z$beta[2]),3.21,ink,wht,.9)
        mid(X(tk),114,znum(tk,0),6.0,subtle)
        rt(L-4,Y(tk),znum(tk,0),6.0,subtle)
        mid(L+44,124,paste0("(",znum(z$beta[1]),", ",znum(z$beta[2]),")"),6.3,cl,"bold")
      }
      vtxt(3,70,"Paired subset (n = 113)",6.22)
      mid(132,134,"All eligible donors (n = 378)   ·   Reference SD units",6.1,ink)
    }
    d50 <- p50$L2[,fg,drop=FALSE]-p50$L0[,fg,drop=FALSE]
    check(all(dim(d50)==c(18,2))&&all(abs(d50)<2.4),"MIN50 检查失败。")
    s3b <- function(){
      headp("b","Retention at 50 nuclei per state")
      tx(0,16,"18 of 113 pairs retained   ·   Colored dots meet MIN50",6.3,subtle)
      for(i in 1:3){
        x <- 49+(i-1)*73;cc <- gcols[i]
        mid(x,28,paste0(dx[i],"   ",pop$Pair50[i],"/",pop$Pair20[i]),6.45,cc,"bold")
        t <- seq_len(pop$Pair20[i])-1
        dot(x-24+4.36*(t%%12),38+4.35*(t%/%12),1.65,ifelse(t<pop$Pair50[i],cc,"#DDE5EA"))
      }
      yy <- function(v)93-v*10.6
      ln(25,yy(c(-1,1,2)),229,yy(c(-1,1,2)),light,.64)
      ln(25,yy(0),229,yy(0),muted,.72,2)
      rt(20,yy(-1:2),znum(-1:2,0),6.0,subtle)
      vtxt(4,90,"Δ log₂ CPM",6.2)
      for(i in 1:3)for(j in 1:2){
        x <- 49+(i-1)*73+(j-1.5)*26;cc <- geneCol[j]
        h <- sort(d50[p50$g==dx[i],j])
        q <- median(h)
        check(abs(q-paired_summary$median[paired_summary$min_nuclei==50&paired_summary$gene==fg[j]&paired_summary$group==dx[i]])<1e-7,"MIN50 中位数不一致。")
        dot(x+((seq_along(h)*.618034)%%1-.5)*13,yy(h),1.74,alpha(cc,.71),wht,.4)
        ln(x-8,yy(q),x+8,yy(q),ink,1.28)
        mid(x,118,signedN(q),6.08,cc,"bold")
      }
      keydot(15,133,teal,"NAMPT");keydot(65,133,purple,"KYNU")
      ln(106,133,117,133,ink,1.28);tx(121,133,"Median MG2 − MG0",6.25,ink)
    }
    s3c <- function(){
      headp("c","Linear and count model estimates for 18 eligible genes")
      tx(0,16,"Diagnosis difference in MG2 − MG0 relative to nonAD. Both models used the same 113 donors.",6.3,subtle)
      keydot(317,4,rust,"lateAD");keydot(360,4,teal,"earlyAD")
      dot(420,4,2,ink);tx(425,4,"LM",6.2);dot(457,4,2,wht,ink,1.0);tx(462,4,"QL",6.2)
      glist <- p$pass
      check(length(glist)==18,"合格基因数变化。")
      xs <- 38.3+26.13*0:17
      y <- function(v)66-v*97
      box(xs[seq(2,18,2)],66,25.9,76,"#F4F7F8")
      tk <- seq(-.4,.4,by=.2)
      ln(25,y(tk),496,y(tk),hair,.52);ln(25,y(0),496,y(0),muted,.79,2)
      rt(21,y(tk),znum(tk,1),6,subtle);vtxt(3,66,"Estimate (log₂)",6.3)
      for(j in 1:2){
        gg <- c("lateAD","earlyAD")[j];cl <- gcols[gg]
        v <- gtab[gtab$group==gg,];v <- v[match(glist,v$gene),]
        X <- xs+(j-1.5)*11
        ln(X-2.56,y(v$beta),X+2.56,y(v$QL_logFC),cl,.98)
        dot(X-2.56,y(v$beta),1.86,cl,cl,.56)
        dot(X+2.56,y(v$QL_logFC),1.82,wht,cl,1.02)
      }
      mid(xs,111,glist,6,ifelse(glist%in%fg,teal,ink),ifelse(glist%in%fg,"bold.italic","italic"))
      tx(0,124,panelCaption,6.12,subtle)
      rt(497,124,"LM, linear model   ·   QL, edgeR quasi-likelihood",6.12,subtle)
    }
    s3d <- function(){
      headp("d","Sensitivity to model specification")
      tx(0,16,"lateAD vs nonAD   ·   MG2 − MG0 in log₂ CPM",6.25,subtle)
      keydot(6,28,geneCol[1],"NAMPT");keydot(56,28,geneCol[2],"KYNU")
      ln(108,25,108,31,alpha(geneCol[1],.32),4.1)
      tx(114,28,"95% CI",6.13,ink)
      xs <- 59+19.75*(0:7);Y <- function(v)56-v*44
      box(xs[1],106,19.4,142,"#EFF5F6")
      tk <- c(.4,0,-.4,-.8);ln(46,Y(tk),209,Y(tk),hair,.54);rt(42,Y(tk),znum(tk,1),5.95,subtle)
      ln(46,Y(0),209,Y(0),muted,.78,2)
      for(j in 1:2){
        df <- sens[sens$group=="lateAD"&sens$term==fg[j],]
        check(identical(df$model,c("Base","Inflammatory","Antiviral","Phagocytic","Pair_batch","Single_batch","Yield","No_batch")),"敏感性模型顺序改变。")
        xc <- xs+(j-1.5)*7.65;cc <- geneCol[j]
        box(xc,(Y(df$lo)+Y(df$hi))/2,5.1,abs(Y(df$hi)-Y(df$lo)),alpha(cc,.24))
        dot(xc,Y(df$beta),2.12,cc,wht,.38)
      }
      mid(xs,107,df$n,6.15,ink,"bold");tx(0,107,"Donors",6.15,ink,"bold")
      y <- 118+8.9*0:6
      tx(0,y,c("Inflammatory","Antiviral","Phagocytic","Pair batch","One batch","Nuclear yield","No batch"),6.02,subtle)
      for(i in 1:7) {
        ln(50,y[i],205,y[i],light,.48)
        dot(xs,y[i],1.58,"#D1DDE2")
        dot(xs[i+1],y[i],2.42,ink)
      }
      mid(xs[1],35,"Base",5.9,ink,"bold")
    }
    s3e <- function(){
      headp("e","Omitting one donor")
      tx(0,16,"113 deletions   ·   log₂ CPM",6.15,subtle)
      X <- function(v)28+(v+.46)*333;Y <- function(v)34-v*562
      xi <- loo[who,"Delta_NAMPT"];yi <- loo[who,"Delta_KYNU"]
      xk <- c(-.45,-.35,-.25);yk <- c(0,-.05,-.1)
      ln(X(xk),34,X(xk),111,light,.58);ln(27,Y(yk),108,Y(yk),light,.58)
      ln(X(baseline["Delta_NAMPT"]),34,X(baseline["Delta_NAMPT"]),111,ax,.72,2)
      ln(27,Y(baseline["Delta_KYNU"]),108,Y(baseline["Delta_KYNU"]),ax,.72,2)
      c1 <- unname(gcols[as.character(p$g)])
      ln(X(xi),31,X(xi),27.5,alpha(c1,.51),.61)
      ln(110,Y(yi),113.5,Y(yi),alpha(c1,.55),.61)
      dot(X(xi),Y(yi),1.54,alpha(c1,.70),wht,.28)
      diamond(X(baseline["Delta_NAMPT"]),Y(baseline["Delta_KYNU"]),2.85,ink,wht,.61)
      rt(23,Y(yk),znum(yk,2),5.95,subtle);mid(X(xk),118,znum(xk,2),5.95,subtle)
      mid(65,128,"NAMPT",6.65,ink,"bold.italic")
      vtxt(3,58,"KYNU",6.6,ink,"bold.italic")
      tx(0,142,"Diagnosis of omitted donor",6.15,subtle)
      for(i in 1:3)keydot(c(3,43,86)[i],153,gcols[i],dx[i],6.04)
      diamond(3,166,2.36,ink);tx(9,166,"All 113 donors",6.2,ink)
    }
    s3f <- function(){
      headp("f","Bootstrap intervals")
      tx(0,16,"5,000 resamples   ·   1 dot ≈ 1%",6.2,subtle)
      X <- function(v)9+(v+1)*78
      for(y0 in c(39,105))ln(X(c(-1,-.5,.5)),y0,X(c(-1,-.5,.5)),y0+43,light,.56)
      ln(X(0),36,X(0),82,ax,.84,2);ln(X(0),105,X(0),148,ax,.84,2)
      for(j in 1:2){
        k <- paste0("Delta_",fg[j]);cc <- geneCol[j]
        z <- bs[bs$term==k,]; b <- c(77,146)[j]
        q <- quantile(boot[good,k],((1:100)-.5)/100,names=FALSE)
        u <- round(q/.041)*.041
        ry <- ave(seq_along(q),u,FUN=seq_along)
        dot(X(u),b-1-(ry-.5)*3.12,1.43,alpha(cc,.87))
        ln(X(z$lo),b+1,X(z$hi),b+1,cc,1.35);diamond(X(z$estimate),b+1,2.78,ink,wht,.6)
        tx(0,b-49,fg[j],6.6,cc,"bold.italic");rt(127,b-49,paste(znum(z$estimate),ci(z$lo,z$hi)),6.12,ink)
      }
      mid(X(c(-1,-.5,0,.5)),155,c("−1.0","−0.5","0","0.5"),6,subtle)
      mid(65,168,"lateAD vs nonAD (log₂ CPM)",6.08,subtle)
    }
    coords <- rbind(c(6,5,194,134),c(220,5,284,134),c(6,147,498,175),
       c(6,331,134,141),c(160,331,174,141),c(356,331,148,141),
       c(6,5,246,135),c(269,5,235,135),c(6,149,498,129),c(6,287,214,184),
       c(239,287,119,184),c(376,287,128,184))
    fns <- list(p3a,p3b,p3c,p3d,p3e,p3f,s3a,s3b,s3c,s3d,s3e,s3f)
    ids0 <- c(paste0("Figure3",letters[1:6]),paste0("FigureS3",letters[1:6]))
    compose <- function(supp=FALSE){
      for(i in (if(supp)7:12 else 1:6))place(fns[[i]],coords[i,1],coords[i,2],coords[i,3],coords[i,4])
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
      draw("Figure3",function()compose(FALSE),W,478,t0)
      draw("FigureS3",function()compose(TRUE),W,478,t0)
      for(j in seq_along(fns)){
        wj <- coords[j,3];hj <- coords[j,4]
        draw(file.path("Panels",ids0[j]),function()place(fns[[j]],5,4,wj,hj),wj+10,hj+8,t0)
      }
    }
    upper <- TRUE
    dir.create(file.path(share,"Uppercase"),showWarnings=FALSE)
    for(t0 in c("pdf","png","tiff")){
      draw("../Uppercase/Figure3A-F",function()compose(FALSE),W,478,t0)
      draw("../Uppercase/FigureS3A-F",function()compose(TRUE),W,478,t0)
    }
    upper <- FALSE
    # English manuscript. Values and interval limits are taken from the model tables.
    txt <- function(x,nm)writeLines(enc2utf8(x),file.path(share,paste0(nm,".txt")),useBytes=TRUE)
    m0 <- paired_summary[paired_summary$min_nuclei==20&paired_summary$gene=="NAMPT",]
    pdx <- subset(state,model=="MG2_minus_MG0"&group=="lateAD")
    valci <- function(tab,i)paste0(znum(tab$beta[i],3)," (95% CI ",znum(tab$lo[i],3)," to ",znum(tab$hi[i],3),")")
    qq <- subset(fil,min_nuclei==20 & scope!="All" & gene=="QPRT")
    hh <- subset(fil,min_nuclei==20 & scope!="All" & gene=="HAAO")
    outMix <- subset(mixfit,model=="Fixed_minus_observed"&group=="lateAD")
    sel <- subset(selection,group=="lateAD"&model=="Paired_subset"&term%in%testID)
    qlat <- subset(gtab,group=="lateAD" & gene%in%fg)
    check(identical(qlat$gene,fg)&&identical(pdx$term,fg)&&identical(outMix$term,fg)&&
        identical(as.character(m0$group),dx)&&identical(qq$scope,c("Paired_MG0","Paired_MG2")),"正文数据顺序不符。")
    txt(c("Paired microglial NAMPT and KYNU expression across diagnostic groups",
      paste0("Of 378 donors with at least 20 prefrontal microglial nuclei, ",n,
        " (",pct(n/378),") contributed at least 20 nuclei each to the homeostatic (MG0) and inflammatory I (MG2) states. The paired analysis included ",
        pop$Pair20[1]," nonAD, ",pop$Pair20[2]," earlyAD and ",pop$Pair20[3]," lateAD donors (Fig. 3a). QPRT had nonzero counts in ",
        qq$detected[1]," MG0 and ",qq$detected[2]," MG2 pseudobulks, but none reached the state-specific expression cutoff. Only ",
        hh$n_CPM_pass[1]," MG0 and ",hh$n_CPM_pass[2]," MG2 pseudobulks met the cutoff for HAAO, below the required 16 per state. Both planned diagnosis-by-state interactions for branch contrasts (I34 and I14) were therefore ineligible for testing (Fig. 3b)."),
      paste0("NAMPT expression was higher in MG2 than in MG0 in ",m0$higher_MG2[1]," of ",m0$n[1]," nonAD, ",m0$higher_MG2[2]," of ",
        m0$n[2]," earlyAD and ",m0$higher_MG2[3]," of ",m0$n[3]," lateAD donors. Median within-donor differences were ",
        znum(m0$median[1]),", ",znum(m0$median[2])," and ",znum(m0$median[3])," log₂ counts per million (CPM), respectively (Fig. 3c). In ",fl[2]," of ",n," pairs, NAMPT was higher in MG2 and KYNU was higher in MG0. Both genes were higher in MG2 in ",fl[1]," pairs (Fig. 3d). The adjusted lateAD versus nonAD difference in MG2 minus MG0 expression was ",
        valci(pdx,1)," log₂ CPM for NAMPT and ",valci(pdx,2)," for KYNU (Fig. 3e)."),
      paste0("Restricting the all-state analysis to paired donors shifted the D34 estimate from ",znum(core$beta[1],3)," to ",
        znum(sel$beta[1],3)," and the D14 estimate from ",znum(core$beta[2],3)," to ",znum(sel$beta[2],3),
        " on the original reference scale (Fig. S3a). Both intervals included zero in each donor set. Only 18 donors met the higher threshold of 50 nuclei per state (Fig. S3b)."),
      paste0("Fixing the MG2 share at the nonAD mean (",pct(weight),") changed the lateAD versus nonAD difference in two-state expression by ",
        valci(outMix,1)," log₂ CPM for NAMPT and ",valci(outMix,2)," for KYNU (Fig. 3f). Among the ",length(p$pass),
        " panel genes eligible in both states, ",panelFinding," (Fig. S3c). The lateAD versus nonAD intervals included zero after each marker adjustment (Fig. S3d). After individual donor deletions, NAMPT estimates ranged from ",znum(min(loo[who,'Delta_NAMPT']),3)," to ",znum(max(loo[who,'Delta_NAMPT']),3)," log₂ CPM. The 95% bootstrap interval was ",znum(bs$lo[bs$term=='Delta_NAMPT'],3)," to ",znum(bs$hi[bs$term=='Delta_NAMPT'],3)," (Fig. S3e,f).")
      ),"Result3_EN")
    txt(c("Figure 3. Paired differences in microglial NAMPT and KYNU expression.",
      "a  MG0 and MG2 nucleus counts for 423 prefrontal cortex (PFC) donors, on square-root axes. Shading indicates ≥20 nuclei in each state. Colors identify the 113 paired donors by diagnosis. Points can overlap.",
      paste0("b  Donors ranked separately by gene and state. The vertical scale shows normalized counts per million (CPM) divided by the state cutoff (MG0, ",znum(qq$cpm_cutoff[1])," CPM and MG2, ",znum(qq$cpm_cutoff[2])," CPM), plotted as log₂(1 + ratio) with original ratio labels. Dots mark donor rank 16. Counts below each plot give the number at or above the cutoff (dashed horizontal line)."),
      "c  Each column represents one donor across all three tracks. Within each diagnostic group, columns descend by the NAMPT difference (MG2 − MG0 in log₂ CPM). Numbers give the fraction with higher expression in MG2 and the median difference. The last track shows the MG2 share of MG0 and MG2 nuclei. The dashed line marks the paired nonAD mean.",
      "d  Ribbon widths count donors classified by the state with higher expression of each gene. Color follows the NAMPT classification. The ribbons describe joint expression patterns in the same donors and carry no temporal meaning.",
      "e  Adjusted lateAD versus nonAD coefficients for all states in 378 donors, then for all states, MG0, MG2 and the within-donor difference in 113 paired donors. Error bars show pointwise 95% confidence intervals (CIs).",
      "f  Change in each donor’s two-state log₂ CPM after fixing the MG2 share at the nonAD mean. Values below the plot give adjusted changes in the lateAD versus nonAD coefficients with 95% CIs.",
      "Figure S3. Selection, model sensitivity and uncertainty in paired analyses.",
      "a  Each contour plot compares an all-state contrast in the full and paired donor sets. From dark to light, contours enclose approximately 20%, 50%, 80% and 95% of the smoothed bootstrap distribution. Diamonds and coordinates give observed estimates. Diagonals indicate equality.",
      "b  Each upper dot represents one MIN20 pair. Colors identify donors meeting MIN50. Below, points show their MG2 minus MG0 differences. Lines and values show medians. The 18 retained pairs were analyzed descriptively.",
      "c  Lines link linear model (LM) and edgeR quasi-likelihood (QL) estimates for each diagnosis comparison. LM measures differences in log₂ CPM differences. QL measures log₂ ratios of state rate ratios. Both used 100 positions for Benjamini–Hochberg (BH) correction. Of 50 genes, 31 failed screening and CTSD was absent.",
      "d  Dots and bands show estimates and pointwise 95% CIs. The matrix identifies each change from the base model. Counts give donors per fit. The first three changes add marker scores individually.",
      "e  Each point pairs both gene estimates after deleting one donor, colored by the omitted donor’s diagnosis. Marginal ticks show the two projections. The diamond and dashed lines indicate the full paired estimates.",
      "f  Each dot represents one of 100 equally spaced mid-quantiles of 5,000 bootstrap estimates. Diamonds mark observed effects. Horizontal lines span the 2.5th to 97.5th percentiles. Panels d–f compare lateAD with nonAD on the MG2 minus MG0 scale."),"Legends_EN")
    txt(c("Supplementary Methods",
      paste0("We retained the published MG0 and MG2 annotations from the Sun et al. ROSMAP atlas. We summed raw counts by donor and state in the PFC. MIN20 required ≥20 nuclei in each state for the same donor (",fmtN(sum(p$d$MG0))," MG0 and ",fmtN(sum(p$d$MG2))," MG2 nuclei). MIN50 was descriptive. We estimated trimmed mean of M-values (TMM) factors jointly across both states at each threshold using all 16,228 genes. All-state libraries were normalized separately."),
      "We ran edgeR filterByExpr within each state using diagnosis groups and effective library sizes. The CPM cutoff was 10⁷ divided by the median effective library size. We required ≥15 total counts and the cutoff in ≥16 of 113 donors (≥4 of 18 at MIN50). We computed log₂ CPM with prior.count = 2. The 194 all-state nonAD donors at MIN20 defined gene means and standard deviations (SDs). M1 and M4 were standardized NAMPT and QPRT. M3 was the mean of standardized KYNU and HAAO, rescaled to unit reference SD. M2 required three of four genes and was ineligible.",
      "We defined D34 = M3 − M4 and D14 = M1 − M4. I34 and I14 subtract the corresponding MG0 contrast from the MG2 contrast. All locked members had to pass in both states. We retained four planned lateAD versus nonAD positions for BH and Holm adjustment, with unavailable values left missing. Secondary branch analyses retained eight BH positions (four branches by two group comparisons). Only M1 qualified for paired testing.",
      "For each eligible gene, we regressed the donor’s MG2 minus MG0 log₂ CPM on diagnosis, age, sex, postmortem interval and all-state PFC batch fractions, omitting the largest summed fraction. Both diagnostic coefficients used nonAD as reference. We used two-sided t tests and HC3 standard errors (94 residual degrees of freedom). All-state subset estimates retained the original normalization and reference. Sensitivity intervals were pointwise.",
      paste0("For the count analysis, we fitted a robust edgeR quasi-likelihood model to ",fmtN(if(reuse) ql_count else sum(p$keep))," genes passing in both states, with TMM offsets, donor intercepts, a state indicator and state interactions with diagnosis and covariates. We tested the two diagnosis-by-state coefficients separately. Each method used BH adjustment across 100 planned positions (50 genes by two comparisons). The models used the same donors. We interpreted the sensitivity analyses descriptively."),
      "We mixed linear TMM CPM using each donor’s MG2 fraction among MG0 and MG2 nuclei or the unweighted mean fraction in paired nonAD donors. We then applied the same prior-count transformation and fitted fixed minus observed values directly. This analysis covers only these two states. Context scores averaged paired log₂ CPM differences across the first 30 distinct measured non-panel markers in source order for MG10, MG11 or MG5, representing inflammatory, antiviral and phagocytic expression.",
      "Paired-state batch fractions gave one nonAD donor a leverage value of 1. For that sensitivity analysis we removed the saturated row and redundant column and verified that both diagnosis coefficients were unchanged. We also restricted to single-batch pairs, omitted batch terms or added log₂ nucleus counts per state. Exploratory checks restricted donors to one PFC batch or to batches represented in all groups.",
      paste0("We resampled donors within diagnosis and paired-inclusion strata, preserving both states (5,000 draws, seed 330031). Each draw refitted models, the all-state reference and the nonAD mixture weight. Expression filters and TMM factors remained fixed. We also deleted each of 378 donors once and summarized the 113 paired deletions separately. ",software),
      "For display, we cross-tabulated the signs of the paired differences without testing the resulting groups. We smoothed paired bootstrap estimates on a common grid with a product Gaussian kernel using 1.25 times the normal-reference bandwidth (bw.nrd0) per axis. Contours show cumulative density mass. Bootstrap dot positions were rounded to 0.041 log₂ units for stacking. Intervals used the unrounded draws."
    ),"Supplementary_Methods_EN")
    writeLines(capture.output(sessionInfo()),file.path(share,"R_sessionInfo.txt"))
    paths <- list.files(fd,recursive=TRUE,full.names=TRUE)
    check(length(paths)==42 && all(file.size(paths)>0) &&
      length(list.files(file.path(share,"Uppercase")))==6,"图形文件未写全。")
    writeLines("COMPLETE",file.path(out,"STATUS.txt"));completeRun <- TRUE
    note("Complete | ",share)
    invisible(out)
  }
  run_result3()
})
