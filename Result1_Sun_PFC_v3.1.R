# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9 | Next SCI v3.1 | Result 1 | Sun / ROSMAP | version 1.0
# 在新的 R 会话执行
# source("E:/AD9/Result1_Sun_PFC_v3.1.R", encoding = "UTF-8")
# 默认只读 01 与 06，生成 14 目录。无联网、无重新分群、无疾病差异检验。
# 依赖 Matrix 和 edgeR。建议 64 位 R，至少 12 GB 可用内存。
# 输出 Share 包含图和汇总表。Local 中保留去标识的供体级数据，请勿公开上传。
# 调试时可用 options(AD9.root="...") 指定同构项目副本，默认 E:/AD9。
# 参考来源 https://compbio.mit.edu/microglia_states/ 及项目既有官方映射
local({
  root <- getOption("AD9.root","E:/AD9")
  check <- function(ok,...) if(!isTRUE(ok)) stop(paste0(...,collapse=""),call.=FALSE)
  check(dir.exists(root),"找不到项目根目录 ",root)
  root <- normalizePath(root,winslash="/",mustWork=TRUE)
  out <- file.path(root,"14_Result1_Sun_PFC_v3.1")
  run <- file.path(out,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  sh <- file.path(run,"Share")
  priv <- file.path(run,"Local")
  figs <- file.path(sh,"Figures")
  tb <- file.path(sh,"Tables")
  cache <- file.path(out,"checkpoints")
  check(!dir.exists(run),"同名目录已存在，请稍后重试。")
  for(f in c(priv,figs,tb,cache)) {
    dir.create(f,recursive=TRUE,showWarnings=FALSE)
    check(dir.exists(f),"无法创建目录 ",f)
  }
  report <- function(...) {
    msg <- paste(format(Sys.time(),"%F %T"),"|",paste0(...,collapse=""))
    message(msg)
    cat(msg,"\n",file=file.path(run,"Run_log.txt"),append=TRUE)
  }
  put <- function(x,name,where=tb) {
    write.csv(x,file.path(where,paste0(name,".csv")),row.names=FALSE,na="NA",
              fileEncoding="UTF-8")
  }
  getcsv <- function(path) read.csv(path,fileEncoding="UTF-8-BOM",check.names=FALSE,
                                   stringsAsFactors=FALSE,comment.char="")
  yes <- function(v) {
    u <- toupper(trimws(as.character(v)))
    check(all(u %in% c("TRUE","FALSE","T","F","0","1")),"Unrecognized flag")
    u %in% c("TRUE","T","1")
  }
  bind <- function(l) { ans <- do.call(rbind,unname(l)); rownames(ans) <- NULL; ans }
  num <- function(v) formatC(v,format="d",big.mark=",")
  pct <- function(v) sprintf("%.1f%%",100*v)
  groups <- c("nonAD","earlyAD","lateAD")
  states <- paste0("MG",c(0:8,10:12))
  cuts <- c(20L,50L)
  genes <- strsplit(paste(
    "NAMPT NMNAT1 NMNAT2 NMNAT3 NAPRT NADSYN1 NMRK1 NMRK2 TDO2 IDO1 IDO2 AFMID",
    "KMO KYNU HAAO ACMSD QPRT CD38 BST1 PARP1 PARP2 PARP10 SIRT1 SIRT2 SIRT3",
    "TXNRD1 TXNRD2 GSR GPX4 G6PD PGD NQO1 SOD2 NNT IDH1 IDH2 TREM2 TYROBP",
    "APOE CD36 MSR1 ITGAM ITGB2 FCER1G CD68 CTSD CTSB CTSL LAMP1 LAMP2")," ")[[1]]
  modules <- list(M1="NAMPT",M2=c("TDO2","IDO1","IDO2","AFMID"),
                  M3=c("KMO","KYNU","HAAO"),M4="QPRT")
  core <- c(modules$M3,modules$M4,modules$M1)
  module <- setNames(rep("Context",50),genes)
  for(k in names(modules)) module[modules[[k]]] <- k
  min_members <- c(M1=1L,M2=3L,M3=2L,M4=1L)
  p01 <- file.path(root,"01_Stage0_Audit")
  p06 <- file.path(root,"06_Stage0_1_3_2_Final_Closure","tables")
  rds <- function(what) file.path(p01,paste0("ROSMAP.ImmuneCells.6regions.snRNAseq.",what,".rds"))
  csv <- function(n) file.path(p06,paste0(n,".csv"))
  paths <- c(counts=rds("counts"),meta=rds("meta"),
             cells=csv("Sun_Official_Microglia_Cell_Identity"),donors=csv("Sun_Final_Donor_QC"),
             labels=csv("Cluster_Identity_Map"),genes=csv("Sun_50Gene_Coverage"),
             markers=csv("Sun_Official_StateMarkers_Extract"))
  # 只在缓存未命中时加载大型稀疏矩阵。所有行均保留，按 PFC 小块进行求和。
  aggregate_counts <- function(info,keys,ids,meta_ids) {
    report("读取原始整数矩阵。整张单核矩阵始终保持稀疏格式。")
    z <- readRDS(paths["counts"])
    check(inherits(z,"dgCMatrix") && identical(dim(z),c(16228L,174420L)) &&
          length(z@x)==287370999L,"原始矩阵类型或维度与 Stage 0 不符。")
    check(identical(colnames(z),meta_ids) && !anyDuplicated(rownames(z)) &&
          !anyNA(rownames(z)) && !is.null(rownames(z)),"原始矩阵与元数据顺序或基因 ID 异常。")
    gi <- match(genes,rownames(z))
    check(identical(genes[is.na(gi)],"CTSD"),"50 基因的缺失名单与 Stage 0 不符。")
    sel <- match(info$cell_id,colnames(z))
    check(!anyNA(sel) && !anyDuplicated(sel),"PFC 细胞条码匹配失败。")
    # 一个列键对应一个供体的一种实际观测到的状态，包括未达 MIN20 的状态。
    gi0 <- gi[!is.na(gi)]
    mat <- matrix(0,nrow(z),length(keys),dimnames=list(rownames(z),keys))
    det <- matrix(0L,length(gi0),nrow(info),dimnames=list(rownames(z)[gi0],NULL))
    col_lib <- numeric(nrow(info))
    blocks <- split(seq_len(nrow(info)),(seq_len(nrow(info))-1L)%/%3200L)
    for(b in seq_along(blocks)) {
      w <- blocks[[b]]
      u <- unique(ids[w])
      a <- z[,sel[w],drop=FALSE]
      check(all(is.finite(a@x)),"非有限计数。")
      check(all(a@x>=0 & a@x==floor(a@x)),"检测到非整数或负计数。")
      col_lib[w] <- Matrix::colSums(a)
      map <- Matrix::sparseMatrix(i=seq_along(w),j=match(ids[w],u),x=1,
                                  dims=c(length(w),length(u)))
      mat[,u] <- mat[,u,drop=FALSE] + as.matrix(a %*% map)
      det[,w] <- as.matrix(a[gi0,,drop=FALSE]>0)
      rm(a,map)
      if(b%%4==0 || b==length(blocks)) report("已汇总 ",max(w)," / ",nrow(info)," 个 PFC 核。")
    }
    check(all(col_lib>0) && sum(mat)==sum(col_lib),"文库计数未守恒。")
    rm(z); invisible(gc())
    storage.mode(mat) <- "integer"
    check(!anyNA(mat),"整数转换溢出。")
    list(state_counts=mat,detected=det,cell_lib=col_lib)
  }
  # 设计矩阵仅作可识别性检查。每位供体用实际批次占比表示，删除一个参照批次。
  design_check <- function(info,nms,arm,cut,d) {
    bs <- sort(unique(info$batch))
    ix <- match(info$subject_id,nms)
    keep <- !is.na(ix)
    B <- as.matrix(table(factor(ix[keep],levels=seq_along(nms)),
                         factor(info$batch[keep],levels=bs)))
    stopifnot(all(rowSums(B)>0))
    B <- B/rowSums(B)
    x <- d[match(nms,d$subject_id),]
    base <- model.matrix(~diagnosis+age+sex+pmi,data=transform(x,diagnosis=factor(diagnosis,groups)))
    active <- which(colSums(B)>0)
    ref <- active[which.max(colSums(B)[active])]
    mod <- cbind(base,B[,setdiff(active,ref),drop=FALSE])
    data.frame(subset=arm,min_nuclei=cut,n=length(nms),multi_batch=sum(rowSums(B>0)>1),
      n_batches=length(active),ref_batch=bs[ref],base_rank=qr(base)$rank,base_columns=ncol(base),
      rank_with_batch=qr(mod)$rank,columns_with_batch=ncol(mod),
      residual_df=nrow(mod)-qr(mod)$rank,full_rank=qr(mod)$rank==ncol(mod))
  }
  main <- function() {
    report("Result 1 v3.1 | ",run)
    for(package in c("Matrix","edgeR")) {
      check(requireNamespace(package,quietly=TRUE),
        "请先在新 R 会话安装或修复 ",package,"。Matrix 为 R 推荐包，edgeR 可用 BiocManager::install('edgeR', ask=FALSE, update=FALSE)。")
    }
    check(all(file.exists(paths)),"缺少输入文件\n",paste(paths[!file.exists(paths)],collapse="\n"))
    fp <- unname(tools::md5sum(paths))
    check(!anyNA(fp),"文件指纹读取失败。")
    put(data.frame(file=basename(paths),bytes=file.size(paths),md5=fp),"Input_manifest")
    report("核对 06 官方状态、01 完整元数据与作者分组。")
    c0 <- getcsv(paths["cells"])
    d0 <- getcsv(paths["donors"])
    lab <- getcsv(paths["labels"])
    lab <- lab[yes(lab$microglia_eligible),]
    lab <- lab[match(states,lab$published_state_id),]
    check(identical(lab$published_state_id,states) &&
          identical(paste0("MG",lab$published_cluster_numeric),states),"官方状态映射不完整。")
    label <- setNames(lab$official_label,states)
    a0 <- getcsv(paths["genes"])
    a0 <- a0[a0$population=="PFC_OFFICIAL_MICROGLIA",]
    check(nrow(a0)==50 && setequal(a0$gene_symbol,genes),"冻结的 50 基因与 06 覆盖表不匹配。")
    a0 <- a0[match(genes,a0$gene_symbol),]
    markers <- getcsv(paths["markers"])
    marker_states <- vapply(genes,function(g)paste(intersect(states,markers$microgliaState[markers$gene==g]),collapse="|"),"")
    put(data.frame(gene=genes,branch=unname(module),official_marker_states=marker_states,
                   in_MG0_or_MG2=genes%in%markers$gene[markers$microgliaState%in%c("MG0","MG2")]),
                   "Panel50_definition_and_marker_overlap")
    meta <- readRDS(paths["meta"])
    stopifnot(nrow(c0)==152459L,nrow(d0)==424L,nrow(meta)==174420L,
              !anyDuplicated(c0$cell_id),!anyDuplicated(d0$subject_id),!anyDuplicated(rownames(meta)))
    v <- yes(c0$subject_valid)
    ci <- match(c0$cell_id,rownames(meta))
    stopifnot(!anyNA(ci),sum(v)==150372L,
              all(as.character(meta$subject[ci[v]])==c0$subject_id[v]),
              all(as.character(meta$brainRegion[ci])==c0$brain_region),
              all(as.character(meta$seurat_clusters[ci])==as.character(c0$full_RDS_numeric_cluster)),
              setequal(c0$subject_id[v],d0$subject_id))
    # 切勿用 full_RDS_numeric_cluster 替代作者 selected microglia 标签。
    c0$state <- paste0("MG",c0$official_microglia_cluster)
    check(setequal(c0$state,states),"作者状态列表与冻结定义不一致。")
    c0$batch <- as.character(meta$batch[ci])
    pf <- v & c0$brain_region=="PFC"
    p <- c0[pf,c("cell_id","subject_id","state","batch")]
    d <- d0[d0$subject_id%in%p$subject_id,c("subject_id","diagnosis","age","sex","pmi","official_microglia_PFC_cells")]
    d <- d[order(d$subject_id,method="radix"),]
    ids <- d$subject_id
    dx <- d$diagnosis
    j <- match(p$subject_id,ids)
    p$diagnosis <- dx[j]
    stopifnot(nrow(p)==66594L,nrow(d)==423L,!anyNA(p),!anyNA(d),all(nzchar(p$batch)),
              all(dx%in%groups),all(meta$ADdiag3types[ci[pf]]==dx[j]),all(meta$msex[ci[pf]]==d$sex[j]),
              all(meta$age_death[ci[pf]]==d$age[j]),all(meta$pmi[ci[pf]]==d$pmi[j]))
    nby <- function(ok) as.integer(table(factor(dx[ok],levels=groups)))
    den <- nby(rep(TRUE,nrow(d)))
    N <- as.matrix(table(factor(p$subject_id,ids),factor(p$state,states)))
    N <- cbind(All=rowSums(N),N)
    stopifnot(all(N[,"All"]==d$official_microglia_PFC_cells),all(den==c(218,132,73)),
              all(nby(N[,"All"]>=20)==c(194,122,62)),
              all(nby(N[,"MG0"]>=20 & N[,"MG2"]>=20)==c(56,39,18)))
    B <- as.matrix(table(factor(p$subject_id,ids),p$batch))
    put(cbind(d,n_batches=rowSums(B>0),as.data.frame.matrix(N)),"PFC_donor_counts",priv)
    put(data.frame(subject_id=ids,B/rowSums(B),check.names=FALSE),"PFC_batch_fractions",priv)
    bb <- table(p$batch,factor(p$diagnosis,groups))
    put(data.frame(batch=rownames(bb),as.data.frame.matrix(bb)),"Batch_by_group_nuclei")
    put(data.frame(subject_id=d0$subject_id,has_PFC=d0$subject_id%in%ids,
                   reason=ifelse(d0$subject_id%in%ids,"Observed","No PFC microglial nuclei")),"PFC_scope",priv)
    put(bind(lapply(states,function(s) data.frame(subject_id=ids,diagnosis=dx,state=s,
           n=N[,s],denominator=N[,1],fraction=N[,s]/N[,1]))),"PFC_state_composition_including_zeros",priv)
    ones <- function(s,h,pair=FALSE) {
      ok <- N[,s]>=h
      if(pair) ok <- ok & N[,"MG0"]>=h
      q <- nby(ok)
      data.frame(min_nuclei=h,state=s,paired_with=if(pair)"MG0" else "None",
        group=c(groups,"All"),eligible=c(q,sum(q)),denominator=c(den,sum(den)),
        pct=100*c(q,sum(q))/c(den,sum(den)))
    }
    coverage <- bind(lapply(cuts,function(h)bind(c(lapply(colnames(N),ones,h=h),
                                     lapply(states[-1],ones,h=h,pair=TRUE)))))
    put(coverage,"Fig1BC_donor_coverage")
    single <- function(h) sapply(states,function(s)nby(N[,s]>=h))
    heat <- t(single(20))
    pairs <- sapply(cuts,function(h) vapply(states[-1],function(s)
               sum(N[,s]>=h & N[,"MG0"]>=h),integer(1)))
    colnames(pairs) <- paste0("MIN",cuts)
    all20 <- N[,"All"]>=20
    both <- N[,"MG0"]>=20 & N[,"MG2"]>=20
    put(data.frame(stage=c("Released immune","Official microglia","Valid donor","PFC",
                            "PFC MIN20","PFC MG0+MG2 MIN20","PFC MG0+MG2 MIN20 nonAD"),
          nuclei=c(nrow(meta),nrow(c0),sum(v),nrow(p),sum(N[all20,1]),
                   sum(N[both,c("MG0","MG2")]),sum(N[both & dx=="nonAD",c("MG0","MG2")])),
          donors=c(NA,NA,nrow(d0),nrow(d),sum(all20),sum(both),sum(both & dx=="nonAD"))),
          "Fig1A_flow")
    report("PFC ",nrow(p)," 核，",length(ids)," 人。MIN20 总体 ",sum(all20),
           "，MG0/MG2 配对 ",sum(both),"，其中 nonAD ",sum(both & dx=="nonAD"),"。")
    designs <- bind(lapply(cuts,function(h) {
      paired <- ids[N[,"MG0"]>=h & N[,"MG2"]>=h]
      rbind(design_check(p,ids[N[,"All"]>=h],"All",h,d),
            design_check(p[p$state%in%c("MG0","MG2"),],paired,"MG0_MG2_paired",h,d))
    }))
    put(designs,"Design_rank_and_batches")
    # PFC 区域先聚合每个非空供体 x 状态，再对所有状态求和，不因状态门槛丢弃任何核。
    keys <- sort(unique(paste(p$subject_id,p$state,sep="@")),method="radix")
    k <- match(paste(p$subject_id,p$state,sep="@"),keys)
    libs <- p[match(keys,paste(p$subject_id,p$state,sep="@")),c("subject_id","state","diagnosis")]
    libs$nuclei <- tabulate(k,length(keys))
    libs$key <- keys
    rownames(libs) <- keys
    tag <- list(algorithm="AD9_raw_aggregate_v1",inputs=fp,keys=keys,genes=genes)
    cf <- file.path(cache,paste0("PFC_raw_",substr(fp[1],1,12),"_",substr(fp[3],1,12),".rds"))
    obj <- if(file.exists(cf)) tryCatch(readRDS(cf),error=function(e) NULL) else NULL
    if(!is.list(obj) || !identical(obj$tag,tag)) {
      obj <- aggregate_counts(p,keys,k,rownames(meta))
      obj$tag <- tag
      temp <- tempfile("new_",tmpdir=cache)
      saveRDS(obj,temp,compress="gzip")
      if(file.exists(cf)) cf <- file.path(cache,paste0("PFC_raw_",basename(run),".rds"))
      if(!file.rename(temp,cf)) { cf <- temp; report("缓存路径改为 ",temp) }
    } else report("复用输入指纹一致的 PFC 原始聚合缓存。")
    mat <- obj$state_counts
    stopifnot(identical(colnames(mat),keys),ncol(obj$detected)==nrow(p),
              all(colSums(mat)==as.numeric(rowsum(obj$cell_lib,k,reorder=TRUE))))
    counts <- matrix(0L,nrow(mat),length(ids),dimnames=list(rownames(mat),ids))
    for(s in states) {
      ii <- which(libs$state==s)
      jj <- match(libs$subject_id[ii],ids)
      counts[,jj] <- counts[,jj,drop=FALSE]+mat[,ii,drop=FALSE]
    }
    stopifnot(identical(rowSums(mat),rowSums(counts)),sum(mat)==sum(obj$cell_lib))
    have <- genes[genes%in%rownames(mat)]
    stopifnot(identical(have,rownames(obj$detected)),length(have)==49L,
              all(a0$cell_denominator==nrow(p)),
              all(rowSums(obj$detected)==a0$nonzero_cells[match(have,genes)]),
              all(rowSums(counts[have,,drop=FALSE])==a0$raw_count_sum[match(have,genes)]))
    report("49 个可观测基因的 PFC 非零核数与原始计数总和均与 06 一致，CTSD 标记为 NA。")
    put(libs,"PFC_state_library_keys",priv)
    writeLines(normalizePath(cf,winslash="/",mustWork=FALSE),file.path(priv,"Raw_checkpoint_path.txt"))
    # 各层面均显示完整分母，表达的检测定义为原始计数至少 1。
    detect <- function(s,h,g) {
      ok <- N[,s]>=h & (g=="All" | dx==g)
      who <- ids[ok]
      cell <- (s=="All" | p$state==s) & (g=="All" | p$diagnosis==g)
      if(s=="All") pb <- counts[have,who,drop=FALSE] else
        pb <- mat[have,paste0(who,"@",s)[seq_along(who)],drop=FALSE]
      nn <- sum(cell)
      nd <- length(who)
      matchg <- match(genes,have)
      nz <- rowSums(obj$detected[,cell,drop=FALSE])[matchg]
      dp <- rowSums(pb>0)[matchg]
      data.frame(row.names=NULL,state=s,min_nuclei=h,group=g,gene=genes,branch=unname(module),
                 feature_present=genes%in%have,nuclei=nn,positive_nuclei=nz,
                 nuclear_fraction=if(nn>0) nz/nn else NA_real_,
                 eligible_donors=nd,positive_donors=dp,
                 donor_fraction=if(nd>0) dp/nd else NA_real_,
                 total_count_eligible=if(nd>0) rowSums(pb)[matchg] else NA_real_)
    }
    by_scope <- bind(lapply(cuts,function(h)bind(lapply(colnames(N),function(s)
                       bind(lapply(c("All",groups),function(g)detect(s,h,g)))))))
    put(by_scope,"Detection_all_states_groups_thresholds")
    pd <- subset(by_scope,state=="All" & min_nuclei==20 & group=="All")
    stopifnot(identical(pd$gene,genes),all(pd$eligible_donors==sum(all20)))
    put(pd,"Fig1D_detection")

    # TMM 使用所有 16,228 个背景基因。按门槛独立计算。
    # 整体小胶质细胞及配对状态分别使用独立的 TMM 参考。
    # 两个状态在同一个配对文库集合内规范化，绝不按状态独立做 z 变换。
    report("计算 TMM、供体检出率和与疾病效应无关的表达筛选。")
    tmm <- function(y) {
      lib <- colSums(y)
      check(all(lib>0),"空的 pseudobulk 文库。")
      nf <- edgeR::calcNormFactors(y,method="TMM")
      check(all(is.finite(nf) & nf>0),"TMM 失败。")
      eff <- lib*nf
      lcp <- edgeR::cpm(y[have,,drop=FALSE],lib.size=eff,log=TRUE,prior.count=2)
      check(all(is.finite(lcp)),"logCPM 含非有限值。")
      list(lib=lib,factor=nf,eff=eff,log=lcp)
    }
    exprcheck <- function(y,eff,who,h,s) {
      gr <- factor(dx[match(who,ids)],levels=groups)
      check(!anyNA(gr) && all(table(gr)>0),"表达筛选缺少所需分组。")
      keep <- edgeR::filterByExpr(y,group=gr,lib.size=eff,min.count=10,min.total.count=15,
                                   large.n=10,min.prop=0.7)
      ix <- match(genes,rownames(y))
      cutoff <- 1e7/median(eff)
      nmin <- min(table(gr))
      nreq <- ceiling(if(nmin>10) 10+(nmin-10)*0.7 else nmin)
      n_ok <- rowSums(sweep(y[have,,drop=FALSE],2,eff/1e6,"/")>=cutoff)
      i <- match(genes,have)
      data.frame(row.names=NULL,min_nuclei=h,scope=s,gene=genes,branch=unname(module),n=length(who),
        feature_present=!is.na(ix),total_count=rowSums(y)[ix],
        detected=rowSums(y[have,,drop=FALSE]>0)[i],cpm_cutoff=cutoff,
        n_CPM_pass=n_ok[i],required_n=nreq,pass=keep[ix])
    }
    do_norm <- function(h) {
      a <- ids[N[,"All"]>=h]
      u <- ids[N[,"MG0"]>=h & N[,"MG2"]>=h]
      y <- counts[,a,drop=FALSE]
      y2 <- mat[,c(paste0(u,"@MG0"),paste0(u,"@MG2")),drop=FALSE]
      m <- tmm(y)
      m2 <- tmm(y2)
      ix <- seq_along(u)
      tab <- rbind(exprcheck(y,m$eff,a,h,"All"),
                   exprcheck(y2[,ix,drop=FALSE],m2$eff[ix],u,h,"Paired_MG0"),
                   exprcheck(y2[,ix+length(u),drop=FALSE],m2$eff[ix+length(u)],u,h,"Paired_MG2"))
      factors <- data.frame(min_nuclei=h,library=c(a,colnames(y2)),
                  subset=rep(c("All","MG0","MG2"),c(length(a),length(u),length(u))),
                  total=c(m$lib,m2$lib),factor=c(m$factor,m2$factor),effective=c(m$eff,m2$eff))
      details <- bind(lapply(core,function(g) {
        b0 <- paste0(u,"@MG0")
        b2 <- paste0(u,"@MG2")
        data.frame(subject_id=u,diagnosis=dx[match(u,ids)],gene=g,branch=unname(module[g]),
               nuclei_MG0=N[u,"MG0"],nuclei_MG2=N[u,"MG2"],
               counts_MG0=y2[g,b0],counts_MG2=y2[g,b2],
               MG0=m2$log[g,b0],MG2=m2$log[g,b2],
               delta_MG2_minus_MG0=m2$log[g,b2]-m2$log[g,b0])
      }))
      put(factors,paste0("TMM_MIN",h),priv)
      # Panel E 只输出 nonAD 中的配对个体值，不含组间表达比较。
      put(details[details$diagnosis=="nonAD",],paste0("Fig1E_nonAD_paired_MIN",h),priv)
      list(filters=tab,paired=details[details$diagnosis=="nonAD",],factors=factors)
    }
    norms <- lapply(cuts,do_norm)
    filters <- bind(lapply(norms,"[[","filters"))
    put(filters,"Panel50_filterByExpr")
    # MIN20 全体中冻结实际成员。若状态层无法复用该成员集，禁止换基因。
    members <- lapply(modules,function(g)
       intersect(g,with(filters,gene[min_nuclei==20 & scope=="All" & pass%in%TRUE])))
    eligibility <- bind(lapply(cuts,function(h) bind(lapply(c("All","Paired_MG0","Paired_MG2"),function(s) {
      valid <- with(filters,gene[min_nuclei==h & scope==s & pass%in%TRUE])
      bind(lapply(names(modules),function(m) {
        mm <- members[[m]]
        data.frame(min_nuclei=h,scope=s,branch=m,required=min_members[[m]],
           defined=paste(modules[[m]],collapse="|"),locked_all20=paste(mm,collapse="|"),
           passed_here=paste(intersect(modules[[m]],valid),collapse="|"),
           eligible=length(mm)>=min_members[[m]] && all(mm%in%valid))
      }))
    }))))
    put(eligibility,"Branch_eligibility")
    tests <- bind(lapply(cuts,function(h)bind(lapply(c("D34","D14","I34","I14"),function(test) {
      sc <- if(startsWith(test,"I")) c("All","Paired_MG0","Paired_MG2") else "All"
      req <- c(if(substr(test,2,2)=="3")"M3" else "M1","M4")
      z <- subset(eligibility,min_nuclei==h & scope%in%sc & branch%in%req & !eligible)
      data.frame(threshold=h,planned_contrast=test,expression_eligible=nrow(z)==0,
                 failed=if(nrow(z)) paste(paste(z$scope,z$branch,sep="/"),collapse=" | ") else "",
                 inference="NOT_TESTED")
    }))))
    put(tests,"Result2_3_expression_gates")
    e <- norms[[1]]$paired
    stopifnot(all(table(e$gene)==56),length(unique(e$subject_id))==56,
              !anyDuplicated(e[,c("subject_id","gene")]))
    es <- bind(lapply(seq_along(cuts),function(i)bind(lapply(core,function(g) {
      w <- norms[[i]]$paired
      w <- w[w$gene==g,]
      bind(lapply(c("MG0","MG2","delta_MG2_minus_MG0"),function(s) {
        x <- w[[s]]
        data.frame(min_nuclei=cuts[i],gene=g,branch=unname(module[g]),group="nonAD",
                   metric=s,n_pairs=length(x),Q1=quantile(x,.25),median=median(x),Q3=quantile(x,.75),
                   raw_positive=if(s=="delta_MG2_minus_MG0") NA else sum(w[[paste0("counts_",s)]]>0))
      }))
    }))))
    put(es,"Fig1E_paired_summary")
    report("MIN20 各通过筛选的基因（分支资格另见表） ",paste(names(members),vapply(members,paste,collapse="|",FUN.VALUE=""),sep="=",collapse=", "))
    report("MIN20 通过表达筛选的对比 ",paste(tests$planned_contrast[tests$threshold==20 & tests$expression_eligible],collapse=", "))

    # ---------- 矢量绘图 ----------
    # 使用 grid 以印刷点定位，PDF/PNG/TIFF 的图层及文字位置一致。
    ink <- "#152C43"; muted <- "#465F73"; faint <- "#DBE5EB"
    teal <- "#007B79"; orange <- "#C55425"; cobalt <- "#30569B"
    cool <- grDevices::colorRampPalette(c("#F3F7FA","#C5DEEB","#649EBD","#2F618E","#13355A"))(101)
    sea <- grDevices::colorRampPalette(c("#EDF6F4","#AFDBD0","#54A99D","#157D79","#004C52"))(101)
    U <- function(x) grid::unit(x,"native")
    pts <- function(x) grid::unit(x/72,"inches")
    txt <- function(x,y,t,fs=9,col=ink,face="plain",align="left",rot=0) {
      grid::grid.text(t,U(x),U(y),just=c(align,"centre"),rot=rot,
                      gp=grid::gpar(fontfamily="sans",fontface=face,fontsize=fs,col=col))
    }
    cen <- function(x,y,t,fs=9,col=ink,face="plain") txt(x,y,t,fs,col,face,"centre")
    rect <- function(x,y,w,h,fill,border=NA,lw=0.6) {
      grid::grid.rect(U(x),U(y),width=pts(w),height=pts(h),
                      gp=grid::gpar(fill=fill,col=border,lwd=lw))
    }
    seg <- function(x1,y1,x2,y2,col=faint,lw=.8) {
      grid::grid.segments(U(x1),U(y1),U(x2),U(y2),
                          gp=grid::gpar(col=col,lwd=lw,lineend="round"))
    }
    dot <- function(x,y,r,col,border=NA,lw=.7) {
      grid::grid.circle(U(x),U(y),r=pts(r),gp=grid::gpar(fill=col,col=border,lwd=lw))
    }
    headp <- function(l,t) {
      txt(0,8,l,15,ink,"bold")
      txt(19,8,t,11.4,ink,"bold")
    }
    scale_bar <- function(x,y,pal,maxval,steps) {
      for(i in 0:99) rect(x+i*.85,y,.94,6,pal[i+1])
      cen(x+steps/maxval*85,y+10,paste0(steps,"%"),7.3,muted)
    }
    flow <- function() {
      headp("A","Donor selection in the Sun / ROSMAP cohort")
      txt(612,8,"Prefrontal cortex (PFC)",8.6,muted,"plain","right")
      xx <- 56+125*(0:4)
      lab1 <- c("Official microglia","Linked to donors","PFC subset","All states combined","MG0 and MG2")
      numbers <- c(nrow(c0),sum(v),length(ids),sum(all20),sum(both))
      lab2 <- paste0(num(numbers),c(" nuclei"," nuclei"," donors"," donors"," donors"))
      lab3 <- c(paste(length(unique(c0$brain_region)),"brain regions"),paste(nrow(d0),"donors"),
                paste(num(nrow(p)),"nuclei"),"MIN20 overall","MIN20 in each state")
      for(i in 1:5) {
        cc <- c(muted,muted,ink,teal,teal)[i]
        seg(xx[i]-54,24,xx[i]+54,24,if(i>=4) teal else "#9BB4C5",1.75)
        cen(xx[i],35,lab1[i],8.7,muted)
        cen(xx[i],50,lab2[i],12,cc,"bold")
        cen(xx[i],64,lab3[i],8.3,muted)
        if(i<5) {
          ax <- xx[i]+62.5
          seg(ax-6,49,ax+6,49,"#87A1AF",1.4)
          seg(ax+2,c(45.5,52.5),ax+6,49,"#87A1AF",1.4)
        }
      }
      txt(2,81,paste0(num(sum(!v))," nuclei lacked a donor ID. MIN20 and MIN50 require at least 20 and 50 nuclei per donor, respectively."),8.5,muted)
    }
    ys <- 54+13.65*(0:11)
    bp <- function() {
      headp("B","Donors meeting MIN20 by state")
      txt(1,24,"Cell values = donor counts",8.35,muted)
      txt(113,24,"Color = % of group",8.35,muted)
      scale_bar(207,19.8,cool,70,c(0,35,70))
      txt(1,42,"State",8.4,muted,"bold")
      gx <- 172+51*(0:2)
      cen(gx,39,groups,8.3,ink,"bold")
      cen(gx,47,paste0("n = ",den),7,muted)
      yy <- ys+4
      for(i in seq_along(states)) {
        emph <- states[i]%in%c("MG0","MG2")
        txt(1,yy[i],states[i],8.7,if(emph)teal else ink,"bold")
        txt(32,yy[i],unname(label[states[i]]),8.35,if(emph)teal else ink)
        f <- heat[i,]/den
        colx <- cool[1+round(100*pmin(f/.7,1))]
        rect(gx,yy[i],49.2,12.4,colx)
        cen(gx,yy[i],as.character(heat[i,]),8.55,ifelse(f>.39,"white",ink),"bold")
      }
    }
    cp <- function() {
      headp("C","Donor overlap with MG0")
      txt(1,25,"Both states must meet the threshold in the same donor.",8.4,muted)
      dot(5,41,3.2,teal); txt(12,41,"MIN20",8.2,teal,"bold")
      dot(61,41,2.85,"white",orange,1.9);txt(69,41,"MIN50",8.2,orange,"bold")
      txt(294,41,"Paired donors",8.3,muted,"plain","right")
      maxx <- ceiling(max(pairs)/50)*50
      xmap <- function(n) 38+n/maxx*190
      ticks <- seq(0,maxx,50)
      seg(xmap(ticks),60,xmap(ticks),215,faint,.8)
      cen(xmap(ticks),54,as.character(ticks),7.5,muted)
      cen(c(250,281),54,c("MIN20","MIN50"),7.35,c(teal,orange),"bold")
      for(i in seq_len(nrow(pairs))) {
        y <- ys[i+1]+4
        if(i%%2==0) seg(1,y-6.8,294,y-6.8,"#F0F4F6",.7)
        txt(1,y,rownames(pairs)[i],8.7,if(i==2)teal else ink,"bold")
        a <- xmap(pairs[i,1]); b <- xmap(pairs[i,2])
        seg(a,y,b,y,"#9BB2BD",2.55)
        dot(a,y,3.2,teal)
        dot(b,y,2.6,"white",orange,1.6)
        cen(250,y,as.character(pairs[i,1]),8.7,teal,"bold")
        cen(281,y,as.character(pairs[i,2]),8.7,orange,"bold")
      }
    }
    # 百分比保留完整精度至 CSV。极小值和接近 100% 的非极值避免误读为 0 或 100。
    perlab <- function(f) ifelse(is.na(f),"NA",ifelse(f>0 & f<.01,"<1",
                           ifelse(f>.99 & f<1,">99",sprintf("%.0f",100*f))))
    dp <- function() {
      headp("D","Detection across the 50-gene panel")
      txt(2,25,sprintf("Percent positive among %s PFC nuclei and %d MIN20 donor pseudobulks.",num(nrow(p)),sum(all20)),8.7,muted)
      txt(420,10,"Detected (%)",8.3,muted)
      scale_bar(475,9,sea,100,c(0,50,100))
      rect(595,8,20,10,"#E5E7EB")
      cen(595,8,"NA",6.8,muted,"bold")
      txt(337,25,"NA = feature absent",8.3,muted)
      xx <- 66+22.26*(0:24)
      for(i in 1:2) {
        indices <- 1:25+25*(i-1)
        y <- 72+74*(i-1)
        for(j in seq_along(xx)) {
          g <- genes[indices[j]]
          txt(xx[j]-1.5,y-11,g,8.4,if(g%in%core)teal else ink,
              if(g%in%core)"bold.italic" else "italic","left",53)
        }
        txt(1,y,"Nuclei",8.3,ink,"bold");txt(1,y+16,"Donors",8.3,ink,"bold")
        for(k in 1:2) {
          yy <- y+16*(k-1)
          f <- if(k==1) pd$nuclear_fraction[indices] else pd$donor_fraction[indices]
          z <- sea[1+round(100*f)]
          z[is.na(f)] <- "#E5E7EB"
          rect(xx,yy,21.4,15,z)
          cen(xx,yy,perlab(f),7.95,ifelse(!is.na(f) & f>=.59,"white",ink),"bold")
        }
      }
    }
    ep <- function() {
      headp("E","Paired expression in nonAD donors")
      txt(1,25,paste0("MG0 and MG2 each met MIN20 in ",length(unique(e$subject_id))," nonAD donors. Lines link states within a donor."),8.55,muted)
      dot(407,8,3.1,cobalt);txt(415,8,"MG0",8.4,cobalt,"bold")
      dot(452,8,3.1,orange);txt(460,8,"MG2",8.4,orange,"bold")
      seg(505,3,505,13,ink,2.2);dot(505,8,3,"white",ink,1.2)
      txt(512,8,"Median and IQR",8.4,ink)
      low <- floor(min(e$MG0,e$MG2)); high <- ceiling(max(e$MG0,e$MG2))
      ticks <- seq(low,high,1)
      ymap <- function(x) 160-103*(x-low)/(high-low)
      xc <- 94+115*(0:4)
      txt(6,109,expression("TMM"~log[2]~"CPM"),8.6,muted,"plain","centre",90)
      txt(25,ymap(ticks),ticks,8,muted,"plain","right")
      for(i in seq_along(core)) {
        g <- core[i]
        q <- e[e$gene==g,]
        ok <- all(with(filters,pass[min_nuclei==20 & gene==g & scope!="All"]))
        cen(xc[i],42,paste0(g,if(ok)"" else "*"),10,ink,"bold.italic")
        seg(xc[i]-50,ymap(ticks),xc[i]+50,ymap(ticks),"#DFE8EB",.72)
        # 固定性横向位移依供体顺序确定，纵坐标无随机扰动。
        off <- 3.9*(2*((seq_len(nrow(q))*.618033989)%%1)-1)
        xp <- c(xc[i]-26,xc[i]+26)
        seg(xp[1]+off,ymap(q$MG0),xp[2]+off,ymap(q$MG2),"#536C8744",.71)
        for(j in 1:2) {
          s <- c("MG0","MG2")[j]
          v0 <- q[[s]]; pos <- q[[paste0("counts_",s)]]>0
          cc <- c(cobalt,orange)[j]
          dot(xp[j]+off,ymap(v0),1.35,ifelse(pos,paste0(cc,"80"),"#FFFFFF"),paste0(cc,"A0"),.45)
          qs <- quantile(v0,c(.25,.5,.75))
          x <- xp[j]+c(-10,10)[j]
          seg(x,ymap(qs[1]),x,ymap(qs[3]),ink,2.25)
          dot(x,ymap(qs[2]),2.8,"white",ink,1.3)
          cen(xp[j],172,s,8.35,cc,"bold")
        }
      }
      txt(1,189,"Open colored points indicate zero counts. * Below the expression threshold in at least one paired state.",8.35,muted)
    }
    # 每个面板单独输出，组合图无顶部 Figure 标签。
    panels <- list(A=flow,B=bp,C=cp,D=dp,E=ep)
    sizes <- rbind(A=c(612,89),B=c(301,217),C=c(294,217),D=c(612,171),E=c(612,197))
    coords <- rbind(A=c(0,0),B=c(0,98),C=c(318,98),D=c(0,330),E=c(0,518))
    draw <- function(sel) {
      grid::grid.newpage()
      if(sel=="All") {
        grid::pushViewport(grid::viewport(x=pts(12),y=grid::unit(1,"npc")-pts(12),
           width=pts(612),height=pts(715),just=c("left","top"),xscale=c(0,612),yscale=c(715,0)))
        seg(0,c(91.5,322,508),612,c(91.5,322,508),"#C9D8DF",.95)
        grid::popViewport()
      }
      for(n in if(sel=="All")names(panels) else sel) {
        xy <- if(sel=="All") coords[n,] else c(0,0)
        wh <- sizes[n,]
        grid::pushViewport(grid::viewport(x=pts(12+xy[1]),y=grid::unit(1,"npc")-pts(12+xy[2]),
              width=pts(wh[1]),height=pts(wh[2]),just=c("left","top"),
              xscale=c(0,wh[1]),yscale=c(wh[2],0)))
        panels[[n]]()
        grid::popViewport()
      }
    }
    render <- function(sel,fmt) {
      wh <- ((if(sel=="All")c(612,715) else sizes[sel,])+24)/72
      f <- file.path(figs,paste0(if(sel=="All")"Figure1A-E" else paste0("Figure1",sel),
                                switch(fmt,pdf=".pdf",png="_300dpi.png",tiff="_600dpi.tiff")))
      if(fmt=="pdf") {
        if(capabilities("cairo")) grDevices::cairo_pdf(f,width=wh[1],height=wh[2],family="sans",bg="white")
        else grDevices::pdf(f,width=wh[1],height=wh[2],useDingbats=FALSE,bg="white",version="1.4")
      } else {
        args <- list(filename=f,width=wh[1],height=wh[2],units="in",
                     res=if(fmt=="png")300 else 600,bg="white")
        if(capabilities("cairo")) args$type <- "cairo"
        if(fmt=="tiff") args$compression <- "lzw"
        do.call(if(fmt=="png")grDevices::png else grDevices::tiff,args)
      }
      tryCatch(draw(sel),finally=grDevices::dev.off())
      check(file.exists(f) && file.size(f)>1000,"图文件输出失败 ",f)
    }
    for(sel in c("All",names(panels))) {
      report("输出 ",if(sel=="All")"Figure 1A-E" else paste0("Figure 1",sel))
      for(fmt in c("pdf","png","tiff")) render(sel,fmt)
    }

    # ---------- 英文结果、图注及可复核的方法 ----------
    pv <- function(g) pd[pd$gene==g,]
    fmt_g <- function(g) {
      w <- pv(g)
      sprintf("%s of %s nuclei (%s) and %d of %d donor pseudobulks (%s)",
              num(w$positive_nuclei),num(w$nuclei),pct(w$nuclear_fraction),
              w$positive_donors,w$eligible_donors,pct(w$donor_fraction))
    }
    e_med <- function(g,s) median(e[e$gene==g,s])
    get_members <- function(s) {
      mm <- members[[s]]
      if(length(mm)) paste(mm,collapse=", ") else "none"
    }
    display <- function(x) if(length(x)) paste(x,collapse=", ") else "none"
    ready <- tests$threshold==20 & tests$expression_eligible
    failed <- tests$threshold==20 & !tests$expression_eligible
    paired_ok <- with(filters,intersect(gene[scope=="Paired_MG0" & min_nuclei==20 & pass%in%TRUE],
                                      gene[scope=="Paired_MG2" & min_nuclei==20 & pass%in%TRUE]))
    low <- setdiff(core,paired_ok)
    runtext <- c(
      "Result 1. Donor representation and transcript detection in prefrontal microglia","",
      sprintf(paste("Of %s microglial nuclei in the published state annotation, %s mapped to %d donors.",
      "The prefrontal cortex (PFC) contributed %s nuclei from %d donors, including %d nonAD, %d earlyAD and %d lateAD donors (Fig. 1A).",
      "At least 20 microglial nuclei were available for %d donors overall and for %d, %d and %d donors in these groups, respectively."),
      num(nrow(c0)),num(sum(v)),nrow(d0),num(nrow(p)),length(ids),den[1],den[2],den[3],sum(all20),
      nby(all20)[1],nby(all20)[2],nby(all20)[3]),"",
      sprintf(paste("At a threshold of 20 nuclei per state, %d donors contributed both homeostatic (MG0) and inflammatory I (MG2) microglia",
                    "(%d nonAD, %d earlyAD and %d lateAD). When the threshold increased to 50 nuclei per state, %d donors remained.",
                    "The corresponding numbers for MG0 and lipid-processing MG4 were %d and %d (Fig. 1B,C)."),
              sum(both),nby(both)[1],nby(both)[2],nby(both)[3],pairs["MG2",2],pairs["MG4",1],pairs["MG4",2]),"",
      sprintf(paste("The expression matrix contained %d of the 50 panel genes. CTSD was absent from the feature list.",
                    "QPRT was detected in %s. NAMPT was detected in %s (Fig. 1D)."),
              length(have),fmt_g("QPRT"),fmt_g("NAMPT")),"",
      sprintf(paste("Among the %d nonAD donors with paired MG0 and MG2 profiles, median NAMPT expression was %.2f and %.2f",
                    "TMM-normalized log2 CPM in MG0 and MG2, respectively. The median within-donor difference (MG2 minus MG0) was %.2f log2 CPM (Fig. 1E)."),
              sum(both & dx=="nonAD"),e_med("NAMPT","MG0"),e_med("NAMPT","MG2"),e_med("NAMPT","delta_MG2_minus_MG0")),"",
      sprintf(paste("In all-microglia pseudobulks, the expression filter retained the following members",
        "of the four candidate branches (M1, %s / M2, %s / M3, %s / M4, %s).",
        "Among the five genes plotted in Fig. 1E, those meeting the filter in both paired states were %s."),
        get_members("M1"),get_members("M2"),get_members("M3"),get_members("M4"),display(intersect(core,paired_ok))))
    writeLines(runtext,file.path(sh,"Result1_EN.txt"))
    legend <- c("Figure 1. Donor coverage and expression of kynurenine-pathway and NAD+ biosynthesis genes in prefrontal microglia.","",
     "A  Donor selection from the published Sun et al. microglial annotation. All states combined includes every PFC microglial nucleus with a valid donor identifier. MIN20 and MIN50 denote at least 20 and 50 nuclei, respectively, for the subset under consideration.","",
     "B  Counts show donors with at least 20 nuclei in the indicated state. Color represents the percentage of all PFC donors in each author-defined group. A donor may contribute to multiple states. MG9 was excluded from the 12 microglial states in the published annotation because it denotes brain-associated macrophages.","",
     "C  Donors contributing both MG0 and each indicated state at each threshold. Each state must independently meet the threshold in the same donor. Columns at right report the exact numbers.","",
     "D  Detection is defined as at least one observed count. The upper row of each block uses all donor-linked PFC microglial nuclei. The lower row uses all-state donor pseudobulks meeting MIN20. Percentages are rounded, with non-extreme values below 1% and above 99% flagged. NA indicates absence from the feature list. Genes highlighted in teal are displayed in E.","",
     sprintf(paste("E  Matched MG0 and MG2 profiles in %d nonAD donors, each with at least 20 nuclei per state.",
       "Each gray line links one donor. Colored points show log2 counts per million (CPM) with TMM normalization and a prior count of 2.",
       "Open colored points denote zero raw counts. Black intervals show the interquartile range with an open circle at the median.",
       "Asterisks mark genes below the expression filter in at least one state when evaluated across all %d eligible donor pairs (%s).",
       "No significance testing was performed in this panel."),sum(both & dx=="nonAD"),sum(both),display(low)),"",
     "Data source: Sun et al., Cell (2023). https://doi.org/10.1016/j.cell.2023.08.037")
    writeLines(legend,file.path(sh,"Figure1_Legend_EN.txt"))
    methods <- c("Result 1 - reproducibility notes","",
      "The selected microglia state labels were joined to the released immune count matrix by exact cell identifiers. All analyses were restricted to the PFC and used the published diagnosis groups. The full immune cluster numbers were used for cross-checking only. Donors without PFC observations did not enter denominators. Zero observations for a given state were retained for donor coverage. Counts for the whole microglial population included every state regardless of its individual cell count.",
      "The primary threshold was 20 nuclei, with 50 for sensitivity. In each state pair, both states were required to pass. All-state counts were summed by donor. Paired counts were summed by donor and state. Nucleus-level detection included all linked nuclei for the specified group and state. Donor-level detection used pseudobulks that met the stated threshold.",
      "TMM factors used the full feature background, independently for the all-state donor set and the pooled MG0/MG2 paired libraries at each threshold. For panel E, both states from the entire eligible paired set shared a single normalization, followed by restriction to the nonAD group for display. The five genes share the same log2 CPM axis. The plotted log2 CPM uses edgeR prior.count=2. No RNA levels were standardized within individual states.",
      "Expression eligibility used edgeR filterByExpr on raw counts, with TMM effective library sizes and the three diagnosis groups. Thresholds used min.count=10, min.total.count=15, large.n=10 and min.prop=0.7. Screening was performed separately in all microglia and each state of the paired set. All-state MIN20 members were locked. At least one of one M1 (NAMPT), three of four M2, two of three M3 and one of one M4 (QPRT) were required for their respective branches. Each downstream comparison must retain the locked members.",
      "D34 and D14 refer to proposed differences M3 minus M4 and M1 minus M4, respectively. I34 and I14 refer to the corresponding within-donor MG2 minus MG0 contrasts. Result 1 assesses measurement feasibility only. It does not calculate disease effects, test differences, infer pathway flux, estimate NAD+ abundance or measure amyloid uptake.",
      "The batch table describes nuclear counts. Design ranks are diagnostics for the diagnosis, age, sex and postmortem interval model, with and without donor-specific batch proportions (largest summed proportion as the omitted batch). The paired diagnostic pools both states for batch proportions. Additional checks are needed before fitting subsequent models.",
      "Source: https://compbio.mit.edu/microglia_states/",
      "Study: Sun et al. https://doi.org/10.1016/j.cell.2023.08.037",
      paste("R",getRversion(),"| Matrix",packageVersion("Matrix"),"| edgeR",packageVersion("edgeR")))
    writeLines(methods,file.path(sh,"Result1_Methods_EN.txt"))
    summary_cn <- c("AD9  |  Result 1  |  v3.1","",
      sprintf("前额叶 %d 位供体，共 %d 个小胶质细胞核。MIN20 总体 %d 位，MG0 与 MG2 配对 %d 位，其中 nonAD %d 位。",length(ids),nrow(p),sum(all20),sum(both),sum(both & dx=="nonAD")),
      paste0("总体 MIN20 下，M3 通过筛选的成员为 ",get_members("M3"),"。"),
      paste0("符合表达条件的预设对比为 ",display(tests$planned_contrast[ready]),"。"),
      paste0("未达到表达条件的预设对比为 ",display(tests$planned_contrast[failed]),"。"),
      "D34 和 D14 分别对应总体 M3 与 M4、M1 与 M4 的差值。I34 和 I14 对应配对 MG2 减 MG0 的差值变化。",
      "Figure 1E 的星号代表未通过至少一种状态的表达筛选，不代表统计显著。未通过筛选保留描述性分布。",
      "本轮只判断表达可测性，不估计 AD 效应。正式建模前还需核对参考组方差和协变量。","",
      "Figures 中含组合图和单图。Tables 中保留完整计数、筛选门槛、分母和可用性记录。",
      "Local 和 checkpoints 仅用于本地复算，不纳入共享包。")
    writeLines(enc2utf8(summary_cn),file.path(sh,"Result1_CN.txt"),useBytes=TRUE)
    writeLines(capture.output(sessionInfo()),file.path(sh,"R_sessionInfo.txt"))
    # 自动生成仅含共享文件的 ZIP。缺少压缩工具不会影响汇总表和图。
    zip_out <- file.path(run,"Result1_Share.zip")
    pack <- function() {
      oldwd <- setwd(sh)
      on.exit(setwd(oldwd),add=TRUE)
      items <- list.files(".",recursive=TRUE)
      if(requireNamespace("zip",quietly=TRUE)) {
        zip::zipr(zip_out,files=items,mode="mirror")
      } else if(.Platform$OS.type=="windows" && nzchar(Sys.which("powershell.exe"))) {
        # 仅使用固定相对路径，在本次新建目录内压缩 Share。
        cmd <- paste("Add-Type -AssemblyName System.IO.Compression.FileSystem",
          "[System.IO.Compression.ZipFile]::CreateFromDirectory((Get-Location).Path,",
          "(Join-Path (Split-Path (Get-Location).Path) 'Result1_Share.zip'))",sep="\n")
        ps <- file.path(run,"pack.ps1")
        writeLines(cmd,ps)
        system2("powershell.exe",c("-NoProfile","-NonInteractive","-File",shQuote(ps)),
                stdout=TRUE,stderr=TRUE)
      } else if(nzchar(Sys.which("zip"))) utils::zip(zip_out,files=items,flags="-q")
      file.exists(zip_out) && setequal(utils::unzip(zip_out,list=TRUE)$Name[
          !grepl("/$",utils::unzip(zip_out,list=TRUE)$Name)],items)
    }
    zipped <- tryCatch(pack(),error=function(e) FALSE)
    if(!isTRUE(zipped)) report("未自动打包或未能核验 ZIP，请使用完整的 Share 目录。")
    writeLines("RESULT1_COMPLETE",file.path(run,"COMPLETE.txt"))
    report("完成。输出目录 ",sh)
    if(isTRUE(zipped)) report("已核对共享压缩包 ",zip_out)
    invisible(run)
  }
  tryCatch(main(),error=function(e) {
    report("未完成 | ",conditionMessage(e))
    writeLines(conditionMessage(e),file.path(run,"ERROR.txt"))
    stop(conditionMessage(e),call.=FALSE)
  })
})
