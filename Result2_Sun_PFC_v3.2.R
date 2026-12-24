# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9  |  Result 2  |  Sun / ROSMAP PFC  |  analysis plan v3.1  |  revised figures v3.2
# 将本文件保存在 E:/AD9/ 下，运行整个文件
# source("E:/AD9/Result2_Sun_PFC_v3.2.R", encoding="UTF-8")
# 默认读取 Result 1 的 14_Result1_Sun_PFC_v3.1/20261219_173735_9708，
# 同级 checkpoints/ 及该次运行的 Local、Share/Tables。不要将 v3.3 图片包当作原始计数。
# 若项目迁移可先设置 Sys.setenv(AD9_ROOT="...")。若时间戳不同，可指定
# Sys.setenv(AD9_R1_RUN="E:/AD9/14_Result1_Sun_PFC_v3.1/实际时间戳")
# 用 AD9_R1_RDS 显式指定已搬迁的原始聚合缓存。不会修改 Result 1 或安装软件。
# 需要 R >= 4.2、edgeR >= 4.2、limma、statmod、Cairo、PNG、TIFF。
# 主模型直接拟合供体内分支差，HC3 标准误按固定的 nonAD 参考值计算。
# 另外按诊断分层重抽 5000 次并重估参考分数，逐供体删除也重估参考。
# 九个计划成员，无合格 M2。主检验四个预留位置，不合格的 I34、I14 一律不估计。
# 默认使用期刊版小写面板，另导出大写 A–F 组合图以衔接 Figure 1。
# 核对原始单核数据可独立运行压缩包中的 Raw_PFC_Check_v3.2.R。
local({
  run_result2 <- function() {
    oopt <- options(stringsAsFactors=FALSE, digits=12, scipen=0, OutDec=".")
    on.exit(options(oopt),add=TRUE)
    check <- function(ok,...) if(!isTRUE(ok)) stop(...,call.=FALSE)
    check(getRversion()>="4.2.0","请使用 R 4.2 或以上版本。")
    for(p in c("edgeR","limma","statmod")) check(requireNamespace(p,quietly=TRUE),"缺少 R 包 ",p,"。请先安装该包。")
    check(packageVersion("edgeR")>="4.2.0","本脚本使用 edgeR v4 的非 legacy QL 拟合。")
    check(all(capabilities(c("png","tiff","cairo"))),"需要 Cairo、PNG 和 TIFF 图形设备。")
    root <- Sys.getenv("AD9_ROOT","E:/AD9")
    check(dir.exists(root),"找不到项目根目录 ",root)
    root <- normalizePath(root,winslash="/")
    parent <- file.path(root,"14_Result1_Sun_PFC_v3.1")
    r1 <- Sys.getenv("AD9_R1_RUN","")
    req <- c(file.path("Local",c("PFC_donor_counts.csv","PFC_state_library_keys.csv","PFC_batch_fractions.csv",
                "TMM_MIN20.csv","TMM_MIN50.csv")),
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
    parent2 <- file.path(root,"15_Result2_Sun_PFC_v3.2")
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
    note("Result 2 v3.2 | ",out);note("Result 1 | ",r1)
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
    rm(obj,y);invisible(gc())
    put(man,"R1_source_fingerprints");put(br,"R1_branch_membership")
    put(data.frame(input=c(req,basename(cp)),md5=unname(tools::md5sum(c(file.path(r1,req),cp)))),"R2_inputs")
    # 批次按供体各批次核数占比入模，省略总占比最大的批次。设计矩阵不按结果筛选协变量。
    design <- function(dd,bb,batch=TRUE,depth=FALSE,logpmi=FALSE){
      x <- cbind(Intercept=1,earlyAD=as.numeric(dd$diagnosis=="earlyAD"),lateAD=as.numeric(dd$diagnosis=="lateAD"),
                 age10=(dd$age-85)/10,Male=as.numeric(dd$sex=="Male"),PMI=if(logpmi)log1p(dd$pmi) else dd$pmi)
      if(batch){
        bb <- bb[,colSums(bb)>0,drop=FALSE]; ref <- which.max(colSums(bb))
        x <- cbind(x,bb[,-ref,drop=FALSE]);attr(x,"ref")<-colnames(bb)[ref]
      }
      if(depth)x <- cbind(x,log2Nuclei=log2(dd$All))
      check(qr(x)$rank==ncol(x) && all(hat(x)<1-1e-7),"设计不可识别或存在杠杆值为 1 的样本。")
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
            source_hashes=frozen),file.path(priv,"Reference_for_R3.rds"))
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
      e <- fit$residuals/(1-h);df <- n-k; cv <- qt(.975,df)
      bind(lapply(c("lateAD","earlyAD"),function(i){
        coef <- fit$coefficients[i,]; se <- sqrt(colSums((e*A[i,])^2))
        check(all(is.finite(se) & se>0),"标准误计算失败。")
        data.frame(group=i,vs="nonAD",term=colnames(Y),n=n,df=df,beta=unname(coef),se=unname(se),
                   lo=unname(coef-cv*se),hi=unname(coef+cv*se),p=unname(2*pt(-abs(coef/se),df)),row.names=NULL)
      }))
    }
    detail <- function(s,y,raw=FALSE){
      out0 <- fit_hc(s$x,y)
      for(v in c("lateAD","earlyAD")){
        u <- with(subset(out0,group==v),setNames(beta,term))
        check(max(abs(c(u["M3"]-u["M4"]-u["D34"],u["M1"]-u["M4"]-u["D14"])))<1e-8,"差值复核失败。")
      }
      data.frame(min_nuclei=s$h,scale=if(raw)"log2_CPM" else "nonAD_SD",out0)
    }
    primary <- detail(a,ya); stricter <- detail(b,yb)
    raw <- rbind(detail(a,score(a$log),TRUE),detail(b,score(b$log),TRUE))
    primary$family <- ifelse(primary$group=="earlyAD","Early6",ifelse(primary$term%in%testID,"Core4","Branches4"))
    primary$q <- primary$holm <- NA_real_
    for(fam in c("Core4","Branches4","Early6")){
      j <- primary$family==fam; N <- if(fam=="Early6")6L else 4L
      primary$q[j] <- adj(primary$p[j],N); primary$holm[j] <- adj(primary$p[j],N,"holm")
    }
    gt <- gates[gates$threshold==20,]
    core <- data.frame(term=testID,exposure="lateAD_vs_nonAD",family_size=4L,
                       status=ifelse(gt$expression_eligible,"ESTIMATED","NOT_ESTIMABLE"),failed=gt$failed,
                       primary[match(testID,primary$term),c("n","beta","se","lo","hi","p","q","holm")],row.names=NULL)
    check(all(is.na(core$q[3:4])) && isTRUE(all.equal(core$q,p.adjust(core$p,method="BH",n=4),check.attributes=FALSE)),
          "主家族校正核对失败。")
    core$n_nonAD <- c(rep(sum(a$g=="nonAD"),2),NA,NA)
    core$n_lateAD <- c(rep(sum(a$g=="lateAD"),2),NA,NA)
    put(core,"01_Core4");put(primary,"02_Branch_effects_MIN20");put(stricter,"03_Branch_effects_MIN50")
    put(raw,"04_Log2CPM_scale");put(fil[fil$scope=="All",],"R1_expression_filter")
    # 组间比较的敏感性模型始终在同一批供体上构建 D34 / D14。
    variant <- function(s,y,label,take=rep(TRUE,nrow(y)),batch=TRUE,depth=FALSE,logpmi=FALSE){
      dd <- s$d[take,,drop=FALSE]; xx <- design(dd,s$b[take,,drop=FALSE],batch,depth,logpmi)
      data.frame(analysis=label,nonAD=sum(dd$diagnosis=="nonAD"),earlyAD=sum(dd$diagnosis=="earlyAD"),
                 lateAD=sum(dd$diagnosis=="lateAD"),fit_hc(xx,y[take,,drop=FALSE]))
    }
    sens <- bind(list(variant(a,ya,"MIN20"),variant(b,yb,"MIN50"),
             variant(b,score(b$log,ref50),"MIN50_refit"),variant(a,ya,"Single_batch",a$d$n_batches==1L),
             variant(a,ya,"No_batch",batch=FALSE),variant(a,ya,"Plus_yield",depth=TRUE),
             variant(a,ya,"Log_PMI",logpmi=TRUE)))
    put(sens,"05_Sensitivity")
    # 描述分组、批次重叠、设计秩和最大杠杆值。
    sets <- list(a,b)
    group_table <- bind(lapply(sets,function(s)bind(lapply(dx,function(g){
      ii <- s$g==g;da <- s$d[ii,]
      summarise <- function(v,tag)setNames(as.list(as.numeric(quantile(v,c(.25,.5,.75)))),paste0(tag,c("_Q1","_median","_Q3")))
      data.frame(min_nuclei=s$h,group=g,n=sum(ii),nuclei=sum(da$All),female=sum(da$sex=="Female"),
       male=sum(da$sex=="Male"),multi_batch=sum(da$n_batches>1),summarise(da$age,"age"),summarise(da$pmi,"PMI"),
       summarise(da$All,"nuclei"),summarise(s$eff[ii],"effective_library"))
    }))))
    put(group_table,"06_Group_summary")
    batch_table <- bind(lapply(sets,function(s){
      m <- model.matrix(~0+s$g);colnames(m)<-dx
      data.frame(min_nuclei=s$h,batch=colnames(s$b),t(s$b>0)%*%m,
                 setNames(as.data.frame(t(round(s$b*s$d$All))%*%m),paste0(dx,"_nuclei")),row.names=NULL)
    }))
    batch_table$batch_number <- rep(seq_len(ncol(B)),length(sets))
    put(batch_table,"07_Batch_overlap")
    put(bind(lapply(sets,function(s) data.frame(min_nuclei=s$h,n=nrow(s$x),n_features=nrow(cnt),
       rank=qr(s$x)$rank,n_columns=ncol(s$x),df=nrow(s$x)-ncol(s$x),batches=ncol(s$b),omitted=attr(s$x,"ref"),
       max_hat=max(hat(s$x)),tmm_max_abs_diff=s$err,background_QL=sum(s$keep),panel_pass=length(s$active)))),"08_Design_QC")
    # 每个阈值都列出 50 个计划位置及两项对比。计数模型保留全转录组中合格的背景基因。
    gene_models <- function(s){
      note("Fitting edgeR QL | MIN",s$h," | ",sum(s$keep)," background genes after filtering")
      hc <- fit_hc(s$x,s$log)
      dge <- edgeR::DGEList(cnt[s$keep,s$take,drop=FALSE],lib.size=s$lib,norm.factors=s$nf)
      fit <- edgeR::glmQLFit(dge,design=s$x,robust=TRUE,legacy=FALSE)
      ct <- bind(lapply(c("lateAD","earlyAD"),function(g){
        tab <- edgeR::glmQLFTest(fit,coef=match(g,colnames(s$x)))$table
        h0 <- hc[hc$group==g,]; k <- match(panel,h0$term);i <- match(panel,rownames(tab))
        check(identical(is.na(i),is.na(k)) && all(is.finite(tab$PValue[i[!is.na(i)]])),"单基因统计量不完整。")
        data.frame(min_nuclei=s$h,group=g,vs="nonAD",n=length(s$g),gene=panel,branch=key$branch,
          status=ifelse(!s$ff$feature_present,"ABSENT",ifelse(s$ff$pass,"ESTIMATED","LOW_EXPRESSION")),
          beta=unname(h0$beta[k]),se=unname(h0$se[k]),lo=unname(h0$lo[k]),hi=unname(h0$hi[k]),p=unname(h0$p[k]),
          QL_logFC=tab$logFC[i],QL_F=tab$F[i],QL_p=tab$PValue[i])
      }))
      ct$q100 <- adj(ct$p,100);ct$QL_q100 <- adj(ct$QL_p,100)
      ct
    }
    gen <- bind(lapply(sets,gene_models))
    put(gen,"09_Panel50_HC3_and_QL")
    # 在每次抽样内一起重估 4 个基因的参考均值、SD 和 M3 SD，保持过滤、TMM 和成员固定。
    # 主效应和 earlyAD 共用拟合，保留不同分支系数的相关性。
    nc <- nrow(a$x)
    ixg <- split(seq_len(nc),a$g)
    tt <- paste(rep(c("lateAD","earlyAD"),each=5),rep(orderB,2),sep="_")
    estimate_draw <- function(ii) {
      yy <- a$log[ii,genes,drop=FALSE]; xx <- a$x[ii,,drop=FALSE]
      vv <- score(yy,reference(yy,a$g[ii]))
      ff <- lm.fit(xx,vv)
      if(ff$rank<ncol(xx))return(rep(NA_real_,10))
      as.vector(t(ff$coefficients[c("lateAD","earlyAD"),,drop=FALSE]))
    }
    check(max(abs(estimate_draw(seq_len(nc))-primary$beta))<1e-8,"抽样模型与原模型不一致。")
    note("Leave-one-donor-out refits and 5,000 diagnosis-stratified donor bootstraps")
    loo <- t(vapply(seq_len(nc),function(i) estimate_draw(seq_len(nc)[-i]),numeric(10)))
    colnames(loo)<-tt
    check(all(is.finite(loo)),"逐人删除后设计不可识别。")
    put(data.frame(subject_id=a$d$subject_id,diagnosis=a$g,leverage=hat(a$x),loo),"Leave_one_out",priv)
    Bn <- 5000L
    set.seed(20261220L,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
    boot <- matrix(NA_real_,Bn,length(tt),dimnames=list(NULL,tt))
    for(j in seq_len(Bn)){
      ii <- unlist(lapply(ixg,function(k) k[sample.int(length(k),length(k),replace=TRUE)]),use.names=FALSE)
      boot[j,] <- estimate_draw(ii)
    }
    good <- complete.cases(boot); check(sum(good)>=.95*Bn,"有效 bootstrap 次数不足。")
    boot <- boot[good,,drop=FALSE]
    note("Valid draws ",nrow(boot),"/",Bn)
    put(data.frame(replicate=which(good),boot),"Bootstrap_effects",priv)
    rs <- bind(lapply(seq_along(tt),function(j){
      v <- boot[,j]; q <- quantile(v,c(.025,.5,.975),names=FALSE)
      data.frame(group=primary$group[j],term=primary$term[j],estimate=primary$beta[j],
        resamples=Bn,valid=nrow(boot),boot_se=sd(v),boot_lo=q[1],boot_median=q[2],boot_hi=q[3],
        loo_n=nrow(loo),loo_min=min(loo[,j]),loo_max=max(loo[,j]),loo_max_abs_change=max(abs(loo[,j]-primary$beta[j])))
    }))
    put(rs,"10_Resampling_intervals")
    donorq <- bind(lapply(c(orderB,genes),function(v) bind(lapply(dx,function(g){
      y <- if(v%in%orderB)ya[a$g==g,v] else a$log[a$g==g,v]
      qq <- unname(quantile(y,c(0,.1,.25,.5,.75,.9,1)))
      data.frame(group=g,term=v,n=length(y),min=qq[1],p10=qq[2],q1=qq[3],median=qq[4],q3=qq[5],p90=qq[6],
             max=qq[7],mean=mean(y),sd=sd(y),unit=if(v%in%orderB)"nonAD_SD" else "log2_CPM")
    }))))
    put(donorq,"11_Unadjusted_distributions")
    # 供体内两个分支的联合统计量单独报告，方便核对直接差值标准误。
    pairs <- list(D34=c("M3","M4"),D14=c("M1","M4"))
    joint <- bind(lapply(names(pairs),function(k)bind(lapply(dx,function(v){
      mm <- ya[a$g==v,pairs[[k]],drop=FALSE]
      data.frame(term=k,group=v,n=nrow(mm),x=colnames(mm)[1],y=colnames(mm)[2],
        spearman=cor(mm[,1],mm[,2],method="spearman"),mean_x=mean(mm[,1]),mean_y=mean(mm[,2]))
    }))))
    put(joint,"12_Joint_descriptive")
    # 各分支共享对照供体，直接拟合 D 可保留协方差项。另行验算。
    AA <- solve(crossprod(a$x),t(a$x))
    er <- lm.fit(a$x,ya)$residuals/(1-hat(a$x))
    joint_beta <- bind(lapply(c("lateAD","earlyAD"),function(v)bind(lapply(names(pairs),function(k){
      u <- pairs[[k]]; vv <- crossprod(er[,u,drop=FALSE]*AA[v,])
      se0 <- sqrt(vv[1,1]+vv[2,2]-2*vv[1,2])
      check(abs(se0-primary$se[primary$term==k & primary$group==v])<1e-8,"供体内协方差复核未通过。")
      data.frame(group=v,term=k,var_first=vv[1,1],var_QPRT=vv[2,2],covariance=vv[1,2],se=se0)
    }))))
    put(joint_beta,"13_HC3_covariance")
    put(data.frame(family=c("Core4","Branches4","Early6","Panel100","QL100"),
        planned_n=c(4,4,6,100,100),estimable_n=c(2,3,5,2*length(a$active),2*length(a$active)),
        tests=c("lateAD: D34, D14, I34, I14","lateAD: M1-M4","earlyAD: M1-M4, D34, D14",
                "HC3: 50 genes x 2 groups","edgeR QL check: 50 genes x 2 groups")),"14_Multiplicity_MIN20")
    # Post hoc audit only. Check the smallest unadjusted D34 value and quantify its influence,
    # retaining the original eligibility rule and all eligible donors.
    ext <- which.min(ya[,"D34"])
    flags <- data.frame(min_nuclei=20L,diagnosis=a$g[ext],nuclei=a$d$All[ext],
           zero_of_four=sum(cnt[genes,a$take[ext]]==0),D34=unname(ya[ext,"D34"]),
           M3=unname(ya[ext,"M3"]),raw_library=unname(a$lib[ext]),
           lateAD_D34_without=unname(loo[ext,"lateAD_D34"]),
           lateAD_D14_without=unname(loo[ext,"lateAD_D14"]),
           earlyAD_M3_without=unname(loo[ext,"earlyAD_M3"]),row.names=NULL)
    check(flags$zero_of_four==4L && flags$nuclei==23 && flags$diagnosis=="earlyAD","Check left-tail observation.")
    put(flags,"15_Tail_diagnostic",priv)
    put(data.frame(metric=c("MIN20 earlyAD M3","MIN50 earlyAD M3 (MIN20 scale)","MIN20 earlyAD M3 without minimum D34 donor",
        "MIN20 lateAD D34","MIN20 lateAD D34 without minimum D34 donor","MIN20 lateAD D14","MIN20 lateAD D14 without minimum D34 donor"),
        estimate=c(primary$beta[6],stricter$beta[6],flags$earlyAD_M3_without,primary$beta[4],
        flags$lateAD_D34_without,primary$beta[5],flags$lateAD_D14_without)),"15_Influence_check")
    # Verify tested families, unadjusted data ranges and scale boundaries.
    for(h in c(20,50)){
      z <- gen[gen$min_nuclei==h,]
      check(nrow(z)==100L && sum(is.finite(z$p))==68L && sum(is.finite(z$QL_p))==68L &&
          sum(z$status=="ABSENT")==2L && all(is.na(z$p[z$status!="ESTIMATED"])) &&
          identical(is.na(z$p),is.na(z$QL_p)),"Panel check failed.")
    }
    check(nrow(boot)==5000L && nrow(loo)==378L && !anyNA(loo),"Incomplete resampling.")
    check(all(range(ya[,4:5])>=-8) && max(ya[,4:5])<=5,"Unexpected score range.")
    check(all(abs(c(primary$lo,primary$hi))<.8) && max(abs(as.matrix(boot[,4:5])))<1.15,"Check axis limits.")
    check(all(a$g==a$d$diagnosis) && sum(a$d$n_batches>1)==45L && sum(b$d$All)==64912L &&
          sum(a$d$All)==66102L && sum(a$d$sex[a$g=="lateAD"]=="Female")==45,"Check denominator.")
    check(all(core$q[1:2]==1) && all(is.na(core$q[3:4])),"Check the four planned slots.")
    # Complementary post hoc diagnostics only. No thresholds, tests or primary estimates changed.
    check(all(gen$gene==rep(panel,4L)),"Gene order differs from the plotted panel.")
    splot <- subset(sens,group=="lateAD" & term%in%testID)
    check(max(abs(c(splot$lo,splot$hi)))<=1,"Check sensitivity plot bounds.")
    qc16 <- bind(lapply(sets,function(ds) {
      h <- hat(ds$x)
      drops <- list(omit_highest_leverage=which.max(h),omit_PMI_min=which.min(ds$d$pmi),
                    omit_PMI_max=which.max(ds$d$pmi))
      bind(lapply(names(drops),function(nm) {
        idx <- drops[[nm]]
        keep <- seq_len(nrow(ds$x))!=idx
        y <- ds$log[keep,genes,drop=FALSE]
        r <- if(ds$h==20)reference(y,ds$g[keep]) else ref
        fit <- fit_hc(ds$x[keep,,drop=FALSE],score(y,r))
        if(ds$h==20)check(max(abs(fit$beta-loo[idx,]))<1e-7,"Deletion fit mismatch.")
        take <- fit$group=="lateAD" & fit$term%in%testID
        data.frame(threshold=ds$h,diagnostic=nm,full_design_hat=h[idx],
          PMI_range_min=min(ds$d$pmi),PMI_range_max=max(ds$d$pmi),fit[take,c("n","group","term","beta","lo","hi")],row.names=NULL)
      }))
    }))
    put(qc16,"16_Design_diagnostics_posthoc")
    # ---- Figure 2 / Figure S2. All graphical elements are drawn from model output. ----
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
      tx(0,4,if(upper)toupper(letter) else letter,8,"#111920","bold")
      tx(11,4,title,7,ink,"bold")
    }
    axes <- function(X,tick,top,bot,laby,dec=1,s=6){
      ln(X(min(tick)),bot,X(max(tick)),bot,"#637D8B",.59)
      ln(X(tick),bot,X(tick),bot+1.7,"#637D8B",.59)
      ln(X(0),top,X(0),bot,"#778C97",.8,2)
      mid(X(tick),laby,znum(tick,dec),s,subtle)
    }
    eff <- function(early=FALSE){
      g <- if(early)"earlyAD" else "lateAD"
      p <- subset(primary,group==g)
      p <- p[match(c("D34","D14","M3","M4","M1"),p$term),]
      headp(if(early)"c" else "a",if(early)"Secondary comparisons in prefrontal microglia" else "Adjusted branch differences in prefrontal microglia")
      rt(499,4,sprintf("%s (n = %s) vs nonAD (n = 194)   |   Model n = 378",g,if(early)122 else 62),6.45,ink,"bold")
      mid(213,17,"Difference in standardized scores",6.2,subtle,"bold")
      tx(0,17,"Outcome",6.25,subtle,"bold")
      mid(352,17,"Estimate (95% CI)",6.25,subtle,"bold")
      mid(436,17,"P",6.35,subtle,"bold.italic");mid(481,17,"BH q",6.3,subtle,"bold")
      ln(0,22,500,22,"#A8BAC2",.65)
      yy <- c(29,41,55,67,79)
      box(250,yy[1],500,10.9,"#EBF6F4");box(250,yy[2],500,10.9,"#F5F0F7")
      X <- function(z)213+z*100
      axes(X,seq(-.8,.8,.4),23,85,91)
      cols <- c(teal,purple,rep("#315B7F",3))
      for(k in 1:5){
        y <- yy[k];cc <- cols[k];v <- p[k,]
        tx(1,y,v$term,6.8,ink,"bold")
        tx(25,y,c("M3 − M4","M1 − M4","KYNU, HAAO","QPRT","NAMPT")[k],6.55,ink,if(k<3)"plain" else "italic")
        ln(X(v$lo),y,X(v$hi),y,cc,1.3);xx <- X(c(v$lo,v$hi));ln(xx,y-1.65,xx,y+1.65,cc,.85)
        if(k<=2)diamond(X(v$beta),y,3.25,cc,wht,.55) else dot(X(v$beta),y,2.15,wht,cc,1.15)
        rt(332,y,znum(v$beta,3),6.6,ink,if(k<3)"bold" else "plain")
        tx(337,y,ci(v$lo,v$hi,3),6.35,ink)
        mid(436,y,fmtp(v$p),6.5);mid(481,y,fmtp(v$q),6.5)
      }
      tx(0,102,if(early)"BH adjustment includes six planned comparisons. M2 did not meet the expression criterion." else
           "BH correction covers four planned contrasts (two estimable) and, separately, four branches (three estimable).",6.05,subtle)
    }
    rain <- function(j){
      k <- c("D34","D14")[j]
      headp(c("b","c")[j],c("D34   KYNU–HAAO score minus QPRT","D14   NAMPT minus QPRT")[j])
      mid(217,4,"Unadjusted",6.15,subtle)
      X <- function(z)38+(z+8)*(184/13)
      axes(X,c(-8,-6,-4,-2,0,2,4),13,94,101,0,6)
      ln(X(4),94,X(5),94,"#637D8B",.59)
      for(i in 1:3) {
        y <- c(27,54,81)[i];v <- sort(ya[a$g==dx[i],k]);co <- gcols[i]
        tx(0,y-2,dx[i],6.4,ink,"bold");tx(0,y+6,paste("n =",length(v)),5.85,subtle)
        r <- density(v,n=360,from=-8,to=5,bw="nrd0")
        xx <- X(r$x); yy <- y-12*r$y/max(r$y)
        poly(c(xx,rev(xx)),c(yy,rep(y,length(xx))),alpha(co,.23))
        curve(xx,yy,co,.83);ln(X(-8),y,X(5),y,alpha(co,.50),.45)
        yy <- y+2.3+((seq_along(v)*.61803399)%%1)*7.8
        dot(X(v),yy,.9,alpha(co,.52))
        qu <- quantile(v,c(.25,.50,.75))
        ln(X(qu[1]),y,X(qu[3]),y,ink,1.65);dot(X(qu[2]),y,1.95,wht,ink,.95)
        if(j==1 && i==2)dot(X(v[1]),yy[1],1.75,wht,co,1)
      }
      mid(130,111,"Donor score difference   ·   Median and IQR",6.25,subtle)
    }
    # Common diverging scale in the main and supplementary gene maps.
    div <- ramp(c("#164980","#6CA6CE","#F8F9F7","#EFA977","#A23C22"))
    barlegend <- function(x,y,w){
      stripe(x,y,w,3.3,div)
      mid(c(x,x+w/2,x+w),y+7,c("−0.6","0","+0.6"),5.75,subtle)
    }
    genes2 <- function(){
      headp("d","Individual genes in the branch scores")
      tx(162,4,"Difference from nonAD in log₂ CPM (95% CI)",6.25,subtle)
      barlegend(407,3.5,84)
      xx <- 58.5+(1:4-.5)*110
      for(j in 1:4){
        x <- xx[j];mid(x,18,genes[j],6.9,ink,"bold.italic")
        for(i in 1:2) {
          gg <- c("lateAD","earlyAD")[i]
          v <- gen[gen$min_nuclei==20 & gen$group==gg & gen$gene==genes[j],]
          y <- 34+(i-1)*23
          if(j==1){dot(2.3,y,2,gcols[gg]);tx(9,y,gg,6.5,ink,"bold")}
          box(x,y,108,21.6,coldiv(v$beta,.6))
          mid(x,y-4.2,paste(znum(v$beta,3),ci(v$lo,v$hi,3)),6.35,ink,"bold")
          mid(x,y+4.3,paste("q =",fmtp(v$q100)),6.15,ink)
        }
      }
      tx(0,75,"KMO fell below the expression threshold. Gene-level q values cover 50 genes and two comparisons (100 planned tests).",6.0,subtle)
    }
    boot_panel <- function(){
      headp("e","Joint distribution of the two estimates")
      tx(0,15,"5,000 donor resamples   ·   lateAD vs nonAD",6.2,subtle)
      X <- function(v)72+v*40;Y <- function(v)69-v*40
      ticks <- seq(-1,1,.5)
      ln(X(0),Y(1.15),X(0),Y(-1.15),"#778C97",.76,2)
      ln(X(-1.15),Y(0),X(1.15),Y(0),"#778C97",.76,2)
      ln(26,23,26,115,"#637D8B",.59);ln(26,115,118,115,"#637D8B",.59)
      ln(X(ticks),115,X(ticks),116.4,"#637D8B",.59)
      ln(24.6,Y(ticks),26,Y(ticks),"#637D8B",.59)
      rt(23,Y(ticks),znum(ticks,1),5.65,subtle)
      mid(X(ticks),120,znum(ticks,1),5.65,subtle)
      tx(4,69,"D14",6.55,ink,"bold","centre",90)
      mid(72,129,"D34",6.55,ink,"bold")
      dot(X(boot[,"lateAD_D34"]),Y(boot[,"lateAD_D14"]),.59,alpha("#125A78",.155))
      diamond(X(core$beta[1]),Y(core$beta[2]),3.7,rust,wht,.86)
      diamond(134,36,3,rust);tx(141,36,"Observed",6.15,ink)
      tx(131,52,"Bootstrap 95% CI",6.05,ink,"bold")
      for(i in 1:2){
        u <- rs[rs$term==testID[i]&rs$group=="lateAD",];y <- 66+(i-1)*27
        tx(131,y,testID[i],6.55,ink,"bold")
        tx(131,y+9,ci(u$boot_lo,u$boot_hi,3),6.2,ink)
      }
    }
    sensitivity <- function(){
      headp("f","Sensitivity of the lateAD estimates")
      rt(290,4,"vs nonAD",6.1,subtle)
      yy <- 31+12.4*(0:6)
      v <- subset(sens,term=="D34"&group=="lateAD")
      tx(0,18,"Model",6.15,subtle,"bold");rt(103,18,"n",6.1,subtle,"bold.italic")
      ln(0,23,290,23,"#A6B9C0",.65)
      box(145,yy[1],290,11.9,"#EDF3F5")
      tx(0,yy,c("MIN20","MIN50","MIN50, refitted scale","Single-batch donors","No batch adjustment","+ log₂ nucleus count","log(1 + PMI)"),6.2)
      rt(103,yy,v$n,6.15,subtle)
      for(j in 1:2){
        X <- function(z)157+(j-1)*94+z*35
        p <- sens[sens$group=="lateAD" & sens$term==testID[j],]
        mid(X(0),18,testID[j],6.7,ink,"bold")
        axes(X,c(-1,-.5,0,.5,1),24,111,117,1,5.7)
        ln(X(p$lo),yy,X(p$hi),yy,dcols[j],1.18)
        dot(X(p$beta),yy,2.1,dcols[j],wht,.5)
      }
      mid(202,128,"Adjusted score difference (95% CI)",6.2,subtle)
    }
    char_panel <- function(){
      headp("a","Donor characteristics")
      tx(0,15,"MIN20 summaries and MIN50 donor counts",6.25,subtle)
      x <- c(0,46,76,116,155,187)
      tx(0,28,"Group",6.1,subtle,"bold")
      mid(x[-1],28,c("MIN20","MIN50","Female","Age","PMI"),6.1,subtle,"bold")
      ln(0,33,199,33,"#A6B9C0",.65)
      for(j in 1:3){
        y <- 40+11.5*(j-1);s <- group_table[j,]
        if(j==2)box(99.5,y,199,11,gray)
        tx(0,y,dx[j],6.45,ink,"bold")
        mid(x[-1],y,c(s$n,group_table$n[j+3],sprintf("%d (%d%%)",s$female,round(100*s$female/s$n)),s$age_median,s$PMI_median),6.25)
      }
      tx(0,72,"Medians for age (years) and PMI (hours)",6,subtle)
    }
    batches2 <- function(){
      headp("b","MIN20 donors contributing to each batch")
      v <- batch_table[batch_table$min_nuclei==20,]
      mm <- as.matrix(v[,dx]);xx <- 32+((1:15)-.5)*16.9
      check(v$batch[1]==attr(a$x,"ref") && v$lateAD[6]==0,"Batch ordering mismatch.")
      tx(0,15,"45 donors contributed to more than one batch.",6.2,subtle)
      stripe(219,4,59,3.3,cool);mid(c(219,248.5,278),11,c("0","15","30"),5.8,subtle)
      mid(xx,28,sprintf("%02d",1:15),6,subtle,"bold")
      for(i in 1:3){
        y <- 40+11.5*(i-1);q <- mm[,i];tx(0,y,dx[i],6.3,ink,"bold")
        box(xx,y,16.1,10.7,cool[1+round(q/30*160)])
        mid(xx,y,q,6.35,ifelse(q>=17,wht,ink),"bold")
        if(any(q==0))box(xx[q==0],y,15.6,10.25,NA,"#465767",.9)
      }
      tx(0,72,"Batch 01 is the reference. Batch 06 contains no lateAD donors.",6,subtle)
    }
    allgenes <- function(){
      headp("d","Associations across the 50-gene panel")
      tx(210,4,"LM, log₂ CPM difference    ·    QL, log₂ fold change",6.05,subtle)
      barlegend(413,3.5,78)
      groups50 <- rep(1:5,c(8,9,8,11,14))
      topgroup <- c("NAD⁺ biosynthesis","Kynurenine pathway and QPRT","NAD⁺ consumption","Redox regulation","Microglial and lysosomal genes")
      t0 <- gen[gen$min_nuclei==20,]
      x <- 52+((1:25)-.5)*17.6
      for(i in 1:2){
        ii <- 1:25+25*(i-1);y0 <- 18+(i-1)*75
        for(k in unique(groups50[ii])){
          w <- x[groups50[ii]==k];mid(mean(w),y0,topgroup[k],6.2,subtle,"bold")
          ln(min(w)-7.8,y0+4.6,max(w)+7.8,y0+4.6,"#88A5B2",.75)
        }
        for(k in 1:25){
          gg <- panel[ii[k]];tx(x[k]-4.3,y0+31.3,gg,6.15,ink,if(gg%in%genes)"bold.italic" else "italic","left",53)
        }
        for(j in 1:4){
          gr <- c("lateAD","lateAD","earlyAD","earlyAD")[j]
          dz <- t0[t0$group==gr,][ii,]; qlm <- (j%%2==0)
          v <- if(qlm)dz$QL_logFC else dz$beta
          q <- if(qlm)dz$QL_q100 else dz$q100
          y <- y0+37.3+(j-1)*8.7+if(j>2)1 else 0
          if(!qlm)tx(0,y+4.4,gr,6.3,ink,"bold")
          rt(48,y,if(qlm)"QL" else "LM",6.05,subtle,"bold")
          cl <- coldiv(v,.6)
          low <- dz$status=="LOW_EXPRESSION";absent <- dz$status=="ABSENT"
          cl[low] <- "#E4E8EB";cl[absent] <- "#83919D"
          box(x,y,16.95,8,cl)
          if(any(low))ln(x[low]-2,y+2,x[low]+2,y-2,"#798792",.94)
          if(any(absent))mid(x[absent],y,"×",6.7,wht,"bold")
          for(h in which(is.finite(q)&q<.05))diamond(x[h],y,2.45,wht,ink,.6)
        }
      }
      diamond(3,167,2.4,wht,ink,.6);tx(9,167,"BH q < 0.05",6.05,ink)
      box(78,167,11,7,"#E4E8EB");ln(76,169,80,165,"#798792",.94);tx(87,167,"Low expression",6.05)
      box(158,167,11,7,"#83919D");mid(158,167,"×",6.5,wht,"bold");tx(167,167,"Absent",6.05)
      rt(499,167,"Each method uses 100 planned tests. The four score genes are in bold.",6.05,subtle)
    }
    del_panel <- function(){
      headp("e","Influence of individual donors")
      rt(242,4,"lateAD vs nonAD",6.1,subtle)
      k0 <- subset(rs,group=="lateAD"&term%in%testID)
      for(j in 1:2){
        dot(c(2,122)[j],15,1.9,dcols[j]);tx(c(6,126)[j],15,testID[j],6.3,ink,"bold")
        tx(c(24,144)[j],15,paste0(znum(k0$loo_min[j],3)," to ",znum(k0$loo_max[j],3)),6.05)
      }
      X <- function(z) 36+log2(z/20)*36.5
      Y <- function(z) 25-z*197
      tx(3,55,"Refitted estimate",6.15,subtle,"plain","centre",90)
      for(h in seq(-.3,0,.1)){
        ln(33.5,Y(h),35,Y(h),"#637D8B",.6);rt(31,Y(h),znum(h,1),5.75,subtle)
      }
      ln(35,22,35,Y(-.3),"#637D8B",.6);ln(35,Y(-.3),241,Y(-.3),"#637D8B",.6)
      xx <- X(a$d$All)
      for(j in 1:2){
        v <- loo[,paste0("lateAD_",testID[j])]
        dot(xx,Y(v),.91,alpha(dcols[j],.48))
        ln(35,Y(core$beta[j]),241,Y(core$beta[j]),ink,.9,2)
      }
      ticks <- c(20,40,80,160,320,640)
      ln(X(ticks),Y(-.3),X(ticks),Y(-.3)+1.7,"#637D8B",.6)
      mid(X(ticks),91,ticks,5.85,subtle)
      mid(137,102,"Nuclei contributed by the omitted donor (log₂ axis)",6.1,subtle)
    }
    raw_panel <- function(){
      headp("f","Contrasts without standardization")
      rt(240,4,"lateAD vs nonAD",6.1,subtle)
      v <- raw[raw$group=="lateAD" & raw$term%in%testID,]
      v <- v[order(match(v$term,testID),v$min_nuclei),]
      tx(0,15,"D34 uses the mean log₂ CPM of KYNU and HAAO for M3.",6.1,subtle)
      X <- function(z) 112+z*64
      axes(X,seq(-.8,.8,.4),23,82,90,1,5.75)
      mid(207,25,"Estimate (95% CI)",6.1,subtle,"bold")
      for(j in 1:4){
        y <- c(34,47,64,77)[j];co <- dcols[v$term[j]]
        tx(0,y,v$term[j],6.4,ink,"bold");tx(19,y,paste0("MIN",v$min_nuclei[j]),5.9)
        ln(X(v$lo[j]),y,X(v$hi[j]),y,co,1.2);dot(X(v$beta[j]),y,2,if(j%%2)co else wht,co,.95)
        mid(207,y,paste(znum(v$beta[j],3),ci(v$lo[j],v$hi[j],3)),5.95)
      }
      mid(112,102,"Adjusted difference (log₂ CPM)",6.1,subtle)
    }
    # Width 510 PostScript points, height 478. The plotting coordinates use physical points.
    coords <- rbind(c(5,4,500,108),c(5,121,243,116),c(263,121,241,116),c(5,249,500,81),
                    c(5,340,194,134),c(215,340,290,134),
                    c(5,4,199,79),c(220,4,285,79),c(5,83,500,108),c(5,194,500,173),
                    c(5,369,242,109),c(265,369,240,109))
    fns <- list(function()eff(FALSE),function()rain(1),function()rain(2),genes2,boot_panel,sensitivity,
                char_panel,batches2,function()eff(TRUE),allgenes,del_panel,raw_panel)
    ids0 <- c(paste0("Figure2",letters[1:6]),paste0("FigureS2",letters[1:6]))
    compose <- function(supp=FALSE){
      for(i in (if(supp)7:12 else 1:6))place(fns[[i]],coords[i,1],coords[i,2],coords[i,3],coords[i,4])
      y <- if(supp)c() else c(114,242,334)
      if(length(y)>0)ln(5,y,505,y,"#B6C8CD",.68)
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
      draw("Figure2",function()compose(FALSE),W,478,t0)
      draw("FigureS2",function()compose(TRUE),W,478,t0)
      for(j in seq_along(fns)){
        wj <- coords[j,3];hj <- coords[j,4]
        draw(file.path("Panels",ids0[j]),function()place(fns[[j]],5,4,wj,hj),wj+10,hj+8,t0)
      }
    }
    upper <- TRUE
    dir.create(file.path(share,"Uppercase"))
    for(t0 in c("pdf","png","tiff")){
      draw("../Uppercase/Figure2A-F",function()compose(FALSE),W,478,t0)
      draw("../Uppercase/FigureS2A-F",function()compose(TRUE),W,478,t0)
    }
    upper <- FALSE
    # ---- Reproducible text, figure keys and quality checks. No donor IDs in Share. ----
    idx <- data.frame(panel=ids0,source=c("01_Core4, 02_Branch_effects_MIN20","11_Unadjusted_distributions (D34)","11_Unadjusted_distributions (D14)",
       "09_Panel50_HC3_and_QL","10_Resampling_intervals","05_Sensitivity","06_Group_summary","07_Batch_overlap",
       "02_Branch_effects_MIN20","09_Panel50_HC3_and_QL, R1_expression_filter","10_Resampling_intervals, 15_Influence_check","04_Log2CPM_scale"))
    put(idx,"Figure_source_index")
    put(data.frame(gene=panel,branch=key$branch,display_band=rep(c("NAD+ biosynthesis","Kynurenine and QPRT","NAD+ consumption",
              "Redox","Microglia and lysosomes"),c(8L,9L,8L,11L,14L))),"FigureS2D_key")
    txt <- function(v,fn)writeLines(enc2utf8(v),file.path(share,paste0(fn,".txt")),useBytes=TRUE)
    stat <- function(s)paste0(znum(s$beta,3)," (95% CI ",znum(s$lo,3)," to ",znum(s$hi,3),", P ",if(s$p<.001)"< 0.001" else paste("=",fmtp(s$p)),", BH q ",if(s$q<.001)"< 0.001" else paste("=",fmtp(s$q)),")")
    vsingle <- subset(sens,analysis=="Single_batch" & group=="lateAD" & term=="D34")
    res0 <- c("Kynurenine-pathway, QPRT and NAMPT expression across Alzheimer’s disease groups","",
      paste0("We analyzed ",fmtN(sum(a$d$All))," prefrontal microglial nuclei from ",nrow(a$x)," donors with at least 20 nuclei each (",
         sum(a$g=="nonAD")," nonAD, ",sum(a$g=="earlyAD")," earlyAD and ",sum(a$g=="lateAD")," lateAD). ",
         "The kynurenine-pathway score (M3) included KYNU and HAAO. KMO did not meet the expression criterion. ",
         "QPRT (M4) and NAMPT (M1) were analyzed individually (Fig. 2a–d and Fig. S2a,b)."),"",
      paste0("For lateAD versus nonAD, the adjusted difference in M3 minus M4 (D34) was ",stat(core[1,]),". ",
         "The corresponding difference in M1 minus M4 (D14) was ",stat(core[2,]),". ",
         "The component estimates were ",znum(primary$beta[1],3)," for M3, ",znum(primary$beta[2],3)," for M4 and ",
         znum(primary$beta[3],3)," for M1, in units of the respective nonAD standard deviations (Fig. 2a)."),"",
      paste0("After resampling donors and re-estimating the reference scales, the 95% percentile intervals were ",
         znum(rs$boot_lo[4],3)," to ",znum(rs$boot_hi[4],3)," for D34 and ",znum(rs$boot_lo[5],3)," to ",znum(rs$boot_hi[5],3),
         " for D14. At the 50-nucleus threshold (n = ",nrow(b$x),"), the corresponding point estimates were ",
         znum(stricter$beta[4],3)," and ",znum(stricter$beta[5],3)," (Fig. 2e,f and Fig. S2e,f). Among the ",vsingle$n," single-batch donors, D34 was ",znum(vsingle$beta,3)," (95% CI ",znum(vsingle$lo,3)," to ",znum(vsingle$hi,3),")."),"",
      paste0("In the secondary earlyAD comparison, the M3 estimate was ",stat(primary[6,]),". ",
        "The earlyAD estimates for D34 and D14 were ",znum(primary$beta[9],3)," and ",znum(primary$beta[10],3),
        ", respectively (Fig. S2c). Of the 50 panel genes, ",length(a$active),
        " met the expression filter, ",sum(a$ff$pass%in%FALSE)," fell below it and CTSD was absent from the feature matrix (Fig. S2d)."))
    eh <- subset(gen,min_nuclei==20 & gene=="HAAO" & group=="earlyAD")
    res0 <- c(res0,"",paste0("For earlyAD versus nonAD, the M3 estimate was ",znum(stricter$beta[6],3),
       " (95% CI ",znum(stricter$lo[6],3)," to ",znum(stricter$hi[6],3),") at MIN50. In a post hoc check omitting the donor with the lowest D34 score, the MIN20 earlyAD M3 estimate was ",
       znum(flags$earlyAD_M3_without,3),". The lateAD estimates were ",znum(flags$lateAD_D34_without,3),
       " for D34 and ",znum(flags$lateAD_D14_without,3)," for D14 (Fig. S2e)."),"",
       paste0("The earlyAD versus nonAD difference in HAAO expression was ",znum(eh$beta,3)," log₂ CPM (95% CI ",
       znum(eh$lo,3)," to ",znum(eh$hi,3),", BH q = ",fmtp(eh$q100),")."))
    sig <- subset(gen,min_nuclei==20 & is.finite(q100) & q100<.05)
    if(nrow(sig)>0)for(i in seq_len(nrow(sig))){
      s <- sig[i,]; res0 <- c(res0,paste0("The ",s$group," versus nonAD estimate for ",
         s$gene," was ",znum(s$beta,3)," log₂ CPM (95% CI ",znum(s$lo,3)," to ",znum(s$hi,3),
         ", BH q = ",signif(s$q100,3),"). The edgeR quasi-likelihood estimate in the same donors was ",znum(s$QL_logFC,3),
         " log₂ fold change (BH q = ",signif(s$QL_q100,3),")."))
    }
    txt(res0,"Result2_EN")
    txt(c("Figure 2. Branch scores and gene expression in prefrontal microglia across Alzheimer’s disease groups.",
      "",
      "a  Adjusted lateAD versus nonAD differences in two contrasts (diamonds) and their components (circles). One pseudobulk per donor pooled all microglial states in the prefrontal cortex (PFC). The model included 194 nonAD, 122 earlyAD and 62 lateAD donors and adjusted for age, sex, postmortem interval (PMI) and batch fractions. M3 combines KYNU and HAAO. M4 and M1 represent QPRT and NAMPT, respectively. D34 = M3 − M4 and D14 = M1 − M4 use standardized scores referenced to nonAD. Bars show pointwise 95% confidence intervals (CIs) with HC3 standard errors. Benjamini–Hochberg (BH) correction retained four planned tests each for the contrasts and the separate branch family.",
      "b,c  Unadjusted donor scores. Dots represent donors, with vertical jitter. Open circles on the baselines and horizontal bars mark medians and interquartile ranges. Densities are scaled to their respective maxima. The outlined earlyAD observation below the baseline in b marks the minimum D34 score. This donor contributed 23 nuclei and had zero counts for all four genes.",
      "d  Adjusted differences relative to nonAD in log₂ counts per million (CPM). Brackets give pointwise 95% CIs. Gene-level BH adjustment covers 100 planned comparisons. Colors in this panel and Fig. S2d share limits of ±0.6.",
      "e  Each point represents paired estimates from one of 5,000 donor bootstrap samples stratified by diagnosis. Reference scores were refitted. The diamond marks the observed pair. Intervals are marginal percentiles.",
      "f  MIN20 and MIN50 require at least 20 and 50 nuclei per donor, respectively. MIN50 retains the MIN20 reference scale unless marked as refitted. Single-batch donors each contributed nuclei to only one batch. Other models omitted batch terms, added log₂ nucleus count or used log(1 + PMI). Bars show pointwise 95% CIs.",
      "",
      "Figure S2. Donor composition, secondary comparisons and sensitivity analyses.",
      "",
      "a  Counts at the two nested thresholds. Sex counts and percentages, median age at death and median PMI refer to MIN20.",
      "b  Numbers of distinct donors per batch. A donor may contribute to several columns. The outline marks a batch with no lateAD donors.",
      "c  Secondary earlyAD versus nonAD estimates from the model in Fig. 2a. BH correction covers four branches and two contrasts, including the ineligible M2 branch.",
      "d  Estimates relative to nonAD from linear models of log₂ CPM (LM) and edgeR quasi-likelihood models of counts (QL). Each method used the same donors and a separate BH family of 100 planned tests. Diamonds mark q < 0.05. Slashes mark low expression and crosses mark a missing feature. Bold gene symbols indicate score members.",
      "e  Estimates from 378 leave-one-donor-out refits plotted against the omitted donor’s nucleus count. Each refit re-estimated the reference scale. Dashed lines mark full-sample estimates. Numbers above the plot are the ranges of these estimates.",
      "f  Unstandardized differences in log₂ CPM. M3 is the arithmetic mean of KYNU and HAAO log₂ CPM. Filled and open circles indicate MIN20 and MIN50. Bars show pointwise 95% CIs."),"Legends_EN")
    txt(c("Supplementary Methods | PFC branch contrasts","",
      "The input was the frozen Result 1 Sun/ROSMAP prefrontal cortex (PFC) checkpoint and its linked donor, state, batch and eligibility tables. We summed integer counts across all available microglial states for each donor, including contributions from sparsely represented states. We applied the nucleus threshold after aggregation. Diagnosis was the author-defined cross-sectional ADdiag3types category, with nonAD as reference. These contrasts do not estimate longitudinal change or quantitative pathology associations.","",
      "Within each threshold, we estimated trimmed mean of M-values (TMM) factors with edgeR on all 16,228 features and verified them against Result 1. We computed log₂ CPM with a prior count of 2 and effective library sizes. filterByExpr used the diagnosis groups, effective library sizes, min.count 10, min.total.count 15, large.n 10 and min.prop 0.7. Membership was fixed using MIN20 without disease-effect selection. M2 required three of TDO2, IDO1, IDO2 and AFMID. Only AFMID passed. M3 required two of KMO, KYNU and HAAO. KYNU and HAAO passed. M1 and M4 required NAMPT and QPRT, respectively.","",
      "We standardized each eligible gene to the MIN20 nonAD mean and sample standard deviation. We averaged the two M3 z scores with equal weights and standardized this average a second time in the same reference group. M1 and M4 used single-gene z scores. We formed D34 = M3 − M4 and D14 = M1 − M4 within each donor, without further scaling. We fitted each difference directly to preserve within-donor covariance. We verified the difference coefficients and their HC3 variances against the corresponding joint branch estimates.","",
      "Ordinary least squares models included an intercept, two diagnosis indicators, linear age at death, sex, linear postmortem interval (PMI) and the proportions of each donor’s nuclei in 14 of 15 batches. We omitted the batch with the largest summed proportion. All eligible donors had the required covariates. We used two-sided t tests and pointwise 95% CIs based on HC3 standard errors and residual degrees of freedom. These intervals condition on the observed reference scale. In a separate sensitivity analysis, we resampled donors with replacement within diagnosis groups 5,000 times, holding the expression filter, membership and TMM factors fixed while re-estimating the reference means and standard deviations. We report percentile intervals. For the leave-one-out estimates we likewise refitted the reference. We examined the minimum D34 score post hoc using the raw gene counts and the corresponding deletion fit. The main analysis retained this donor. Additional post hoc checks omitted the donor with the highest leverage or the lowest or highest PMI in each sample. These refits retained TMM factors and used the MIN20 reference, refitting that reference for MIN20 deletions.","",
      "The primary lateAD family included D34, D14 and their planned MG2 versus MG0 interactions I34 and I14. Result 1 excluded the interaction tests because QPRT failed in both paired states and M3 failed to retain both members at MIN20. Unavailable tests remained NA. Both BH and Holm corrections used n = 4. For secondary inference, we used separate BH families of four lateAD branches and six earlyAD comparisons (four branches plus two differences). These family sizes include the untestable M2 branch. Secondary analyses do not replace the primary contrasts.","",
      "For the gene panel we fitted log₂ CPM linear models with HC3 standard errors and checked gene-level findings with robust edgeR v4 quasi-likelihood fits on integer counts. The latter retained full effective library sizes, included the same design and estimated dispersion trends on all genes passing filterByExpr. BH correction used all 50 genes and two contrasts (100 positions), separately for each method and threshold. MIN50 results are sensitivity checks. Low-expression or absent features retained NA values. The two models estimate different quantities. We also fitted unstandardized log₂ CPM branch differences, an alternative nonAD scale estimated among MIN50 donors and the models in Fig. 2f. No additional sensitivity comparison was promoted to a primary test.","",
      paste0("Software used for this run included R ",getRversion(),", edgeR ",packageVersion("edgeR"),", limma ",packageVersion("limma"),
             " and statmod ",packageVersion("statmod"),". The bootstrap seed was 20261220. Valid resamples numbered ",nrow(boot)," of ",Bn,".")),"Supplementary_Methods_EN")
    txt(capture.output(sessionInfo()),"R_sessionInfo")
    check(length(list.files(fd,recursive=TRUE))==42L,"图件未全部生成。")
    check(length(list.files(file.path(share,"Uppercase")))==6L,"Missing uppercase files.")
    note("Completed | D34 ",znum(core$beta[1],3)," | D14 ",znum(core$beta[2],3)," | ",share)
    writeLines("COMPLETE",file.path(out,"STATUS.txt"))
    completeRun <- TRUE
    invisible(out)
  }
  run_result2()
})
