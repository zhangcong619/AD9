# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9 | Next SCI v3.1 | Supplementary Figure S1
# 用法：将脚本放在项目根目录，在干净的 R 会话中执行
# source("E:/AD9/FigureS1_Sun_PFC_v3.1.R", encoding="UTF-8")
# A 为公开坐标的 PFC 子集。B 为新建的 PFC 图谱。主分析沿用作者的 MG 编号。
# 01、06、14 目录只读。完整包中的 S1_UCSC_PFC.rds 放在脚本旁可离线运行。
# 首次运行需读取 631 MB 稀疏 RDS，建议 64 位 R、至少 12 GB 可用内存。
# 不自动安装包，不修改现有细胞注释，不进行疾病组间检验。
local({
  root <- getOption("AD9.root","E:/AD9")
  check <- function(x,...) if(!isTRUE(x)) stop(paste0(...,collapse=""),call.=FALSE)
  check(dir.exists(root),"未找到 AD9 目录 ",root)
  root <- normalizePath(root,winslash="/")
  p14 <- file.path(root,"14_Result1_Sun_PFC_v3.1")
  p06 <- file.path(root,"06_Stage0_1_3_2_Final_Closure","tables")
  p01 <- file.path(root,"01_Stage0_Audit")
  # 默认优先选用本次实际上传的运行记录。可显式设置 options(AD9.S1.run="目录名")。
  pinned <- getOption("AD9.S1.run","20261219_173735_9708")
  pick <- file.path(p14,pinned)
  runs <- list.dirs(p14,recursive=FALSE,full.names=TRUE)
  valid <- runs[file.exists(file.path(runs,"COMPLETE.txt"))]
  if(!pick%in%valid && is.null(getOption("AD9.S1.run")) && length(valid)) pick <- tail(sort(valid),1)
  check(file.exists(file.path(pick,"COMPLETE.txt")),"没有可用的 Result 1 完成记录 ",pick)
  out <- file.path(root,"14S1_Result1_Sun_PFC_v3.1")
  run <- file.path(out,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  share <- file.path(run,"Share")
  fig <- file.path(share,"Figures")
  tb <- file.path(share,"Tables")
  priv <- file.path(run,"Local")
  cache <- file.path(out,"checkpoints")
  check(!dir.exists(run),"运行目录重名，请重新执行。")
  for(d in c(fig,tb,priv,cache)) {
    dir.create(d,recursive=TRUE,showWarnings=FALSE)
    check(dir.exists(d),"无法写入 ",d)
  }
  logmsg <- function(...) {
    line <- paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),"|",paste0(...,collapse=""))
    message(line)
    cat(line,"\n",file=file.path(run,"Run_log.txt"),append=TRUE)
  }
  rd <- function(f) {
    check(file.exists(f),"缺少输入 ",f)
    read.csv(f,fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE,check.names=FALSE,comment.char="")
  }
  put <- function(x,name,dir=tb) write.csv(x,file.path(dir,paste0(name,".csv")),row.names=FALSE,
                                         na="NA",fileEncoding="UTF-8")
  bind <- function(x) { x <- do.call(rbind,unname(x)); rownames(x) <- NULL; x }
  fmt <- function(x) formatC(as.integer(x),format="d",big.mark=",")
  sc <- paste0("MG",c(0:8,10:12))
  core <- c("KMO","KYNU","HAAO","QPRT","NAMPT")
  pkgs <- c("Matrix","RSpectra","uwot","igraph")
  seed <- 20261219L
  src <- "https://cells.ucsc.edu/rosmap-ad-aging-brain/microglia-states/UMAP_coordinates.coords.tsv.gz"
  md5 <- function(f) unname(tools::md5sum(f))
  refhash <- "291179585ce1b7381628dba5dd1e7543"
  # 参考坐标按 ID 连接，从不依赖原始矩阵的列顺序。离线副本用已验证映射表的指纹绑定顺序。
  get_ref <- function(p,all_ids,id_hash) {
    choices <- c(file.path(root,"S1_UCSC_PFC.rds"),file.path(cache,"S1_UCSC_PFC.rds"))
    hit <- choices[file.exists(choices)]
    if(length(hit)) {
      if(identical(hit[1],choices[1])) check(md5(hit[1])=="04a8e4fc27377d0f62091fcd561f8d36","离线坐标文件的指纹不一致，请使用随附的 RDS。")
      a <- readRDS(hit[1])
      check(identical(a$mapping_md5,id_hash) && identical(a$source_md5,refhash) &&
            identical(a$source,src) && nrow(a$xy)==nrow(p) && ncol(a$xy)==2 &&
            all(is.finite(a$xy)),"坐标缓存与 06 官方映射不一致，请检查文件版本。")
      logmsg("加载核验过的 UCSC PFC 坐标。")
      return(a$xy)
    }
    f <- file.path(root,"S1_UCSC_UMAP_coordinates.tsv.gz")
    if(!file.exists(f)) {
      logmsg("仅下载公开的坐标表。本地原始数据不会上传。")
      f <- file.path(cache,"UCSC_UMAP_coordinates.tsv.gz")
      if(!file.exists(f) || md5(f)!=refhash) {
        old <- options(timeout=max(300,getOption("timeout")))
        on.exit(options(old),add=TRUE)
        rc <- try(utils::download.file(src,f,mode="wb",quiet=TRUE),silent=TRUE)
        check(identical(rc,0L),"无法下载参考坐标。请从完整压缩包把 S1_UCSC_PFC.rds 放到 E:/AD9/。")
      }
    }
    check(md5(f)==refhash,"UCSC 坐标版本发生变化。请使用本次已核验的离线坐标。")
    z <- read.delim(gzfile(f),header=FALSE,quote="",comment.char="",
                    col.names=c("cell","x","y"),colClasses=c("character","numeric","numeric"))
    check(nrow(z)==152459L && !anyDuplicated(z$cell) && setequal(z$cell,all_ids),
          "官方坐标未能与 152459 个条码一一对应。")
    xy <- unname(as.matrix(z[match(p$cell_id,z$cell),c("x","y")]))
    check(all(is.finite(xy)),"发现无效坐标。")
    saveRDS(list(mapping_md5=id_hash,source_md5=refhash,source=src,xy=xy),choices[2],version=3)
    xy
  }
  # 候选面板中所有实际存在的基因均从归一化分母、选特征、PCA 和图推断中排除。
  # 标记基因展示另行使用完整文库。先按核计数，再按作者状态汇总，不做推断。
  prepare <- function(path,p,panel,markers) {
    logmsg("加载只读计数矩阵。按细胞 ID 选择 PFC。")
    a <- readRDS(path)
    check(inherits(a,"dgCMatrix") && identical(dim(a),c(16228L,174420L)) &&
          !anyDuplicated(rownames(a)) && !anyDuplicated(colnames(a)),"原矩阵格式或特征 ID 异常。")
    ii <- match(p$cell_id,colnames(a))
    stopifnot(!anyNA(ii),!anyDuplicated(ii),identical(setdiff(panel,rownames(a)),"CTSD"))
    x <- a[,ii,drop=FALSE]
    rm(a); invisible(gc())
    lib <- Matrix::colSums(x)
    nf <- diff(x@p)
    stopifnot(all(lib>0),all(nf>0),length(lib)==66594L)
    # 从发表的每个状态 marker 表中依原次序取前两个可测、非面板且不重复的基因。
    # 完整的状态 x marker 结果另存长表。对原始状态作内部描述。
    sel <- character()
    for(s in sc) {
      cand <- intersect(as.character(markers$gene[markers$microgliaState==s]),rownames(x))
      cand <- setdiff(cand,c(panel,sel))
      check(length(cand)>=2,"缺少可展示的 marker ",s)
      sel <- c(sel,cand[1:2])
    }
    keep <- intersect(unique(c(markers$gene,panel)),rownames(x))
    G <- Matrix::sparseMatrix(i=seq_len(nrow(p)),j=match(p$state,sc),x=1,dims=c(nrow(p),length(sc)))
    sizes <- as.numeric(Matrix::colSums(G))
    det <- matrix(0,length(keep),length(sc),dimnames=list(keep,sc))
    avg <- det
    for(w in split(keep,ceiling(seq_along(keep)/250))) {
      v <- x[w,,drop=FALSE]
      det[w,] <- sweep(as.matrix((v>0) %*% G),2,sizes,"/")
      v@x <- log1p(v@x*rep(1e4/lib,diff(v@p)))
      avg[w,] <- sweep(as.matrix(v %*% G),2,sizes,"/")
    }
    zscore <- t(scale(t(avg)))
    pos <- as.matrix(x[core,,drop=FALSE]>0)
    library_minus <- lib-Matrix::colSums(x[intersect(panel,rownames(x)),,drop=FALSE])
    check(all(library_minus>0),"排除面板后发现空文库。")
    # 逐块计算表达量矩，避免把全基因 x 全部细胞核转为稠密矩阵。
    eligible <- setdiff(rownames(x),panel)
    eligible <- eligible[!grepl("^MT-",eligible)]
    lognorm <- function(m) {
      m@x <- log1p(m@x*rep(1e4/library_minus,diff(m@p)))
      m
    }
    logmsg("按均值分层选取 2000 个高变基因。")
    # 按列分块且保持压缩列格式，每一块仅访问一次。
    sm <- ss <- nz <- setNames(numeric(nrow(x)),rownames(x))
    for(i in split(seq_len(ncol(x)),ceiling(seq_len(ncol(x))/2500))) {
      v <- x[,i,drop=FALSE]
      nz <- nz+Matrix::rowSums(v>0)
      v@x <- log1p(v@x*rep(1e4/library_minus[i],diff(v@p)))
      sm <- sm+Matrix::rowSums(v)
      v@x <- v@x^2
      ss <- ss+Matrix::rowSums(v)
    }
    mu <- sm/ncol(x)
    variance <- pmax((ss-sm^2/ncol(x))/(ncol(x)-1),0)
    eligible <- eligible[nz[eligible]>=ceiling(.01*ncol(x)) & variance[eligible]>0]
    check(length(eligible)>=2000,"合格基因不足 2000。")
    f <- data.frame(gene=eligible,mean=mu[eligible],disp=log(variance[eligible]/mu[eligible]),
                    n_detected=nz[eligible],row.names=NULL)
    f <- f[order(f$mean,f$gene,method="radix"),]
    f$bin <- ceiling(20*seq_len(nrow(f))/nrow(f))
    f$score <- ave(f$disp,f$bin,FUN=function(z) as.numeric(scale(z)))
    f <- f[order(-f$score,f$gene,method="radix"),]
    hv <- head(f$gene,2000)
    stopifnot(!any(hv%in%panel),all(is.finite(head(f$score,2000))))
    v <- lognorm(x[hv,,drop=FALSE])
    rm(x);invisible(gc())
    # 扣除每个技术批次的基因均值。矩阵运算等价于先中心化再计算协方差。
    # 不使用 MG 编号、AD 分组、年龄或供体分组选择特征和确定图结构。
    logmsg("批次内中心化，计算标准化表达矩阵的前 50 个主成分。")
    bb <- factor(p$batch)
    Z <- Matrix::sparseMatrix(i=seq_len(ncol(v)),j=as.integer(bb),x=1)
    nb <- as.double(Matrix::colSums(Z))
    means <- sweep(as.matrix(v %*% Z),2,nb,"/")
    # 密集部分只含 2000 x 2000 的协方差矩阵。分块计算，降低内存峰值。
    xtx <- matrix(0,nrow(v),nrow(v))
    for(w in split(seq_len(ncol(v)),ceiling(seq_len(ncol(v))/1800))) {
      xw <- as.matrix(v[,w,drop=FALSE])
      xtx <- xtx+tcrossprod(xw)
    }
    cv <- (xtx-tcrossprod(sweep(means,2,sqrt(nb),"*")))/(ncol(v)-1L)
    sdv <- sqrt(diag(cv))
    check(all(is.finite(sdv) & sdv>1e-8),"批次内标准差为零。")
    corr <- cv/outer(sdv,sdv)
    set.seed(seed)
    de <- RSpectra::eigs_sym(corr,k=50,which="LA",opts=list(tol=1e-7))
    check(de$nconv==50L && all(de$values>0),"主成分计算未收敛。")
    V <- de$vectors
    sg <- sign(V[cbind(max.col(t(abs(V)),ties.method="first"),1:ncol(V))])
    V <- sweep(V,2,sg,"*")
    loading <- V/sdv
    pc <- as.matrix(Matrix::crossprod(v,loading))-crossprod(means,loading)[as.integer(bb),]
    dimnames(pc) <- list(NULL,paste0("PC",1:50))
    stopifnot(max(abs(apply(pc,2,var)-de$values))<1e-4)
    rownames(V) <- hv
    colnames(V) <- colnames(pc)
    list(pc=pc,pve=de$values/sum(diag(corr)),V=V,hv=head(f,2000),nfeature=nf,lib=lib,
         det=det,avg=avg,z=zscore,sel=sel,pos=pos)
  }
  # Leiden 对 UMAP 优化前的高维邻域图聚类，二维投影不参与分群。
  cluster_map <- function(pc,states,batch,donor) {
    set.seed(seed+1L)
    logmsg("建立 30 维余弦近邻图并运行 UMAP，固定随机种子，单线程优化。")
    uu <- uwot::umap(pc[,1:30],n_neighbors=30L,n_components=2L,metric="cosine",
             min_dist=.3,spread=1,n_epochs=200L,init="spectral",nn_method="annoy",
             n_trees=50L,search_k=3000L,n_threads=1L,n_sgd_threads=1L,
             ret_extra="fgraph",verbose=FALSE)
    xy <- unname(as.matrix(uu$embedding))
    H <- uu$fgraph
    check(!is.null(H) && nrow(H)==nrow(pc) && all(is.finite(xy)),"未获得有效的邻域图。")
    H <- Matrix::drop0((H+Matrix::t(H))/2)
    diag(H) <- 0
    H <- Matrix::drop0(H)
    gr <- igraph::graph_from_adjacency_matrix(H,mode="undirected",weighted=TRUE,diag=FALSE)
    calcari <- function(i,j) {
      m <- table(i,j); c2 <- function(v)sum(v*(v-1)/2)
      u <- c2(rowSums(m)); v <- c2(colSums(m))
      expect <- u*v/c2(sum(m))
      (c2(m)-expect)/((u+v)/2-expect)
    }
    res <- c(.5,1,1.5)
    labs <- lapply(res,function(r) {
      logmsg("Leiden modularity，resolution = ",r)
      set.seed(seed+2L)
      fit <- igraph::cluster_leiden(gr,objective_function="modularity",weights=igraph::E(gr)$weight,
                           resolution=r,n_iterations=4L)
      m <- as.integer(igraph::membership(fit))
      sprintf("C%02d",match(m,order(-tabulate(m))))
    })
    names(labs) <- c("r05","r10","r15")
    qs <- bind(lapply(seq_along(res),function(k) {
      v <- labs[[k]]
      data.frame(resolution=res[k],primary=res[k]==1,communities=length(unique(v)),
         n_smallest=min(table(v)),n_largest=max(table(v)),ARI_to_MG=calcari(v,states),
         ARI_to_batch=calcari(v,batch),ARI_to_donor=calcari(v,donor),
         ARI_to_resolution1=calcari(v,labs[[2]]))
    }))
    list(layout=xy,lab=labs,qs=qs)
  }
  main <- function() {
    logmsg("使用 Result 1 记录 ",basename(pick))
    missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
    check(!length(missing),"请先在干净 R 会话中安装或修复 ",paste(missing,collapse=", "))
    check(packageVersion("igraph")>="2.1.0" && packageVersion("uwot")>="0.2.0",
          "需要 igraph >= 2.1.0 和 uwot >= 0.2.0。")
    # 核对旧版输入文件名和指纹，避免混用两个分析批次。
    man <- rd(file.path(pick,"Share","Tables","Input_manifest.csv"))
    files <- ifelse(grepl("[.]rds$",man$file),file.path(p01,man$file),file.path(p06,man$file))
    names(files) <- man$file
    check(length(files)==7 && all(file.exists(files)),"01 或 06 缺少 ",paste(man$file[!file.exists(files)],collapse=", "))
    want <- c("ROSMAP.ImmuneCells.6regions.snRNAseq.counts.rds","ROSMAP.ImmuneCells.6regions.snRNAseq.meta.rds",
              "Sun_Official_Microglia_Cell_Identity.csv","Sun_Final_Donor_QC.csv","Cluster_Identity_Map.csv",
              "Sun_50Gene_Coverage.csv","Sun_Official_StateMarkers_Extract.csv")
    check(setequal(want,man$file) && all(md5(files)==man$md5),"输入与 Result 1 的 MD5 不一致，未继续。")
    files <- files[want]
    ident <- rd(files[3]); lab <- rd(files[5]); markers <- rd(files[7])
    tab <- rd(file.path(pick,"Local","PFC_donor_counts.csv"))
    panel <- rd(file.path(pick,"Share","Tables","Panel50_definition_and_marker_overlap.csv"))$gene
    stopifnot(length(panel)==50,!anyDuplicated(panel),setequal(panel,unique(rd(files[6])$gene_symbol)))
    sel <- toupper(as.character(ident$subject_valid))=="TRUE" & ident$brain_region=="PFC"
    p <- ident[sel,c("cell_id","subject_id","official_microglia_cluster")]
    p$state <- paste0("MG",p$official_microglia_cluster)
    meta <- readRDS(files[2]); mi <- match(p$cell_id,rownames(meta))
    p$batch <- as.character(meta$batch[mi])
    p$group <- as.character(meta$ADdiag3types[mi])
    si <- match(p$subject_id,tab$subject_id)
    stopifnot(nrow(p)==66594L,nrow(tab)==423L,!anyDuplicated(p$cell_id),!anyDuplicated(tab$subject_id),
              !anyNA(mi),!anyNA(si),!anyNA(p),all(p$group==tab$diagnosis[si]),
              all(as.character(meta$subject[mi])==p$subject_id),all(as.character(meta$brainRegion[mi])=="PFC"),
              setequal(sc,p$state),all(table(factor(p$subject_id,tab$subject_id),factor(p$state,sc))==as.matrix(tab[,sc])))
    stopifnot(sum(tab$All>=20)==378L,sum(tab$MG0>=20 & tab$MG2>=20)==113L)
    logmsg("七份输入与原运行一致，423 位供体 x 12 个状态逐项核对通过。")
    xy <- get_ref(p,ident$cell_id,md5(files[3]))
    label <- lab$official_label[match(sc,lab$published_state_id)]
    rm(meta,ident); invisible(gc())
    versions <- vapply(pkgs,function(z)as.character(packageVersion(z)),"")
    key <- list(recipe="S1_norm_batch_pca_1",input=md5(files),panel=panel,versions=versions,
                seed=seed,ids=p$cell_id)
    cached <- function(name,fun) {
      fn <- file.path(cache,paste0(name,".rds"))
      a <- if(file.exists(fn)) tryCatch(readRDS(fn),error=function(e)NULL) else NULL
      if(is.list(a) && identical(a$key,key)) {
        logmsg("复用指纹匹配的缓存 ",name)
        return(a$x)
      }
      x <- fun()
      tmp <- tempfile(tmpdir=cache)
      saveRDS(list(key=key,x=x),tmp,compress=FALSE)
      check(file.copy(tmp,fn,overwrite=TRUE),"无法写入缓存 ",name)
      unlink(tmp)
      x
    }
    data <- cached("PFC_PCA",function()prepare(files[1],p,panel,markers))
    det1 <- rd(file.path(pick,"Share","Tables","Fig1D_detection.csv"))
    stopifnot(all(rowSums(data$pos)==det1$positive_nuclei[match(core,det1$gene)]))
    new <- cached("PFC_graph",function()cluster_map(data$pc,p$state,p$batch,p$subject_id))
    logmsg("完成降维和聚类，主分辨率 1.0 共 ",new$qs$communities[2]," 簇，ARI = ",round(new$qs$ARI_to_MG[2],3))

    # 正式导出：供体 ID、细胞条码、降维坐标和逐核 QC 始终保留在本地。
    com <- new$lab$r10
    cc <- sort(unique(com))
    G <- table(factor(p$state,levels=sc),factor(com,levels=cc))
    freq <- prop.table(G,1)
    nmg <- rowSums(G)
    nc <- colSums(G)
    layout2 <- new$layout
    qc <- data.frame(PC=1:50,variance_pct=data$pve*100,cumulative_pct=cumsum(data$pve)*100,
          spearman_depth=as.numeric(cor(data$pc,log1p(data$lib),method="spearman")),
          spearman_features=as.numeric(cor(data$pc,data$nfeature,method="spearman")))
    put(qc,"PCA_diagnostics")
    put(data$hv,"PCA_input_genes")
    put(new$qs,"Leiden_resolution_check")
    put(data.frame(state=rep(sc,length(cc)),cluster=rep(cc,each=length(sc)),n=as.vector(G),
          fraction_of_state=as.vector(freq),fraction_of_cluster=as.vector(prop.table(G,2))),"State_by_cluster")
    put(data.frame(state=sc,annotation=label,nuclei=as.numeric(nmg),
          donors=sapply(sc,function(s)length(unique(p$subject_id[p$state==s]))),
          leading_cluster=cc[max.col(as.matrix(freq),ties.method="first")],
          leading_fraction=apply(freq,1,max)),"Reference_states")
    mixsum <- function(v,attr) {
      m <- table(v,attr)
      top <- apply(m,1,max)
      data.frame(level=rownames(m),nuclei=rowSums(m),categories_present=rowSums(m>0),
         largest_fraction=top/rowSums(m),effective_categories=1/rowSums(prop.table(m,1)^2))
    }
    mix <- mixsum(com,p$batch)
    mix$unique_donors <- mixsum(com,p$subject_id)$categories_present
    mix$largest_donor_fraction <- mixsum(com,p$subject_id)$largest_fraction
    mix$median_library <- as.numeric(tapply(data$lib,com,median)[mix$level])
    mix$median_features <- as.numeric(tapply(data$nfeature,com,median)[mix$level])
    put(mix,"Cluster_technical_summary")
    put(as.data.frame(table(cluster=com,batch=p$batch)),"Cluster_batch_counts")
    put(data.frame(gene=panel,feature_observed=panel%in%rownames(data$avg),
          used_in_PCA=panel%in%data$hv$gene,used_as_display_marker=panel%in%data$sel),"Panel_exclusion")
    ng <- nrow(data$det)
    genes <- rownames(data$det)
    marks <- data.frame(gene=rep(genes,length(sc)),state=rep(sc,each=ng),
      panel=rep(genes%in%panel,length(sc)),in_display=rep(genes%in%data$sel,length(sc)),
      n=rep(nmg,each=ng),detected=as.vector(round(sweep(data$det,2,nmg,"*"))),
      pct_detected=100*as.vector(data$det),mean_log1p=as.vector(data$avg),z=as.vector(data$z))
    put(marks,"All_markers_and_panel_by_state")
    put(subset(marks,in_display),"Displayed_marker_bubbles")
    put(data.frame(order=seq_along(data$sel),source_state=rep(sc,each=2),gene=data$sel),"Marker_key")
    put(data.frame(gene=core,n_positive=rowSums(data$pos),n_total=nrow(p),pct_positive=100*rowMeans(data$pos)),
        "Target_detection")
    put(data.frame(p,depth=data$lib,n_features=data$nfeature,reference_x=xy[,1],reference_y=xy[,2],
            new_x=layout2[,1],new_y=layout2[,2],new$lab),"Nucleus_coordinates_and_clusters",priv)
    saveRDS(list(cell_id=p$cell_id,PC=data$pc,loading=data$V),file.path(priv,"PCA.rds"))
    put(man,"Result1_input_manifest")
    # ---------- 布局。所有数字以印刷点为单位 ----------
    ink <- "#142B43"; subtle <- "#486176"; hair <- "#D7E2E9"; teal <- "#007975"
    orange <- "#C8542A"; blue <- "#2F5D9A"; white <- "#FFFFFF"
    pals <- setNames(c("#2C69B0","#38A28A","#D85D36","#7F5CAA","#E3A122","#C1417D",
                      "#508233","#2D405D","#10A4C2","#963C31","#B582C3","#86714F"),sc)
    palc <- setNames(if(length(cc)<=20) c("#227E82","#D47343","#4F66B0","#C44974","#8EA636","#8E62A8",
        "#E6A12D","#2A9EC2","#784E40","#C479B9","#5B7853","#465577","#B33432","#6C9B99",
        "#AF7D0C","#188550","#6D74B2","#9C5050","#316B8D","#6C6357")[seq_along(cc)] else
        grDevices::hcl.colors(length(cc),"Dynamic"),cc)
    ramp <- function(cols) grDevices::colorRampPalette(cols,space="Lab")(101L)
    hm <- ramp(c("#F5F8FA","#B6DFE1","#4AAFB1","#126B88","#132F5A"))
    dz <- ramp(c("#365BA1","#91BADA","#EFF2F0","#F6AF74","#B83235"))
    points <- function(x) grid::unit(x/72,"inches")
    U <- function(x) grid::unit(x,"native")
    tx <- function(x,y,s,sz=8.5,col=ink,face="plain",align="left",angle=0) {
      grid::grid.text(s,U(x),U(y),just=c(align,"centre"),rot=angle,
                    gp=grid::gpar(fontfamily="sans",fontsize=sz,fontface=face,col=col))
    }
    mid <- function(x,y,s,sz=8.5,col=ink,face="plain") tx(x,y,s,sz,col,face,"centre")
    line <- function(x,y,x1,y1,col=hair,lw=.8) grid::grid.segments(U(x),U(y),U(x1),U(y1),
            gp=grid::gpar(col=col,lwd=lw,lineend="round"))
    box <- function(x,y,w,h,fill,border=NA,lw=.5) grid::grid.rect(U(x),U(y),points(w),points(h),
            gp=grid::gpar(fill=fill,col=border,lwd=lw))
    dot <- function(x,y,r,col,border=NA,lw=.55) grid::grid.circle(U(x),U(y),r=points(r),
            gp=grid::gpar(fill=col,col=border,lwd=lw))
    title <- function(l,s,sub=NULL) {
      tx(0,8,l,15,ink,"bold");tx(19,8,s,11.3,ink,"bold")
      if(!is.null(sub)) tx(1,24,sub,8.3,subtle)
    }
    stripe <- function(x,y,colors,w,h=5) {
      box(x+(0:100)*w/101,y,w/101+.15,h,colors)
    }
    # 等比例坐标映射，不裁剪离群点。位置与群标签相互独立。
    frame <- function(xy,x,y,w,h) {
      rx <- range(xy[,1]); ry <- range(xy[,2])
      scale <- .967*min(w/diff(rx),h/diff(ry))
      cbind(x+w/2+(xy[,1]-mean(rx))*scale,y+h/2-(xy[,2]-mean(ry))*scale)
    }
    # 600 dpi 核散点图层在内存中栅格化。文字、标尺、热图、气泡保留为 PDF 矢量。
    # 在每个像素以固定、随机打乱的顺序合成核点，保证所有核的绘制机会相同。
    set.seed(seed+77L)
    perm <- sample.int(nrow(p))
    layers <- new.env(parent=emptyenv())
    cloud <- function(name,xy,x,y,w,h,color,rad=.5,order=perm) {
      ax <- frame(xy,0,0,w,h)
      if(!exists(name,envir=layers,inherits=FALSE)) {
        W <- round(w*600/72); H <- round(h*600/72)
        xx <- pmin(W,pmax(1,round(ax[,1]*W/w)))
        yy <- pmin(H,pmax(1,round(ax[,2]*H/h)))
        k <- round(rad*600/72)
        ix <- expand.grid(a=-k:k,b=-k:k)
        ix <- ix[ix$a^2+ix$b^2<=(rad*600/72+.27)^2,]
        # 从外缘向中心填充，不让先绘制的点心被相邻点的外圈遮掉。
        ix <- ix[base::order(ix$a^2+ix$b^2,decreasing=TRUE),]
        canvas <- matrix(0L,H,W)
        palette <- unique(c(white,unname(color)))
        code <- match(color,palette)
        basepos <- yy[order]+(xx[order]-1L)*H
        check(min(xx)>k && max(xx)+k<=W && min(yy)>k && max(yy)+k<=H,"UMAP 图层超出范围。")
        colors <- code[order]
        shifts <- ix$a*H+ix$b
        if(startsWith(name,"atlas") || grepl("^g[1-5]$",name)) {
          # 先画所有灰色核，再叠放高亮核，避免阳性小群被盖住。
          for(u in unique(colors)) {
            base <- basepos[colors==u]
            for(offset in shifts) canvas[base+offset] <- u
          }
        } else for(offset in shifts) canvas[basepos+offset] <- colors
        canvas[canvas==0L] <- 1L
        assign(name,list(indices=canvas,palette=palette),envir=layers)
      }
      draw <- get(name,envir=layers)
      raster <- matrix(draw$palette[draw$indices],nrow=nrow(draw$indices))
      grid::grid.raster(grDevices::as.raster(raster),U(x+w/2),U(y+h/2),width=points(w),
                        height=points(h),interpolate=FALSE)
      invisible(sweep(ax,2,c(x,y),"+"))
    }

    tags <- function(loc,k,names,xmax,yfirst,ylast) {
      # 仅对文字做轻微避让，点坐标不动。
      anchor <- t(vapply(names,function(n)apply(loc[k==n,,drop=FALSE],2,median),numeric(2)))
      taken <- matrix(numeric(),ncol=2)
      for(j in seq_along(names)) {
        a <- anchor[j,]
        xy0 <- expand.grid(dx=seq(-48,48,4),dy=seq(-32,32,4))
        xy0 <- xy0[order(xy0$dx^2+xy0$dy^2),]
        for(i in seq_len(nrow(xy0))) {
          v0 <- a+as.numeric(xy0[i,])
          if(v0[1]<13 || v0[1]>xmax-13 || v0[2]<yfirst+5 || v0[2]>ylast-5) next
          if(!nrow(taken) || all(abs(v0[1]-taken[,1])>25 | abs(v0[2]-taken[,2])>12)) break
        }
        if(sum((a-v0)^2)>100) line(a[1],a[2],v0[1],v0[2],ink,1)
        # 对文字描白边，保留周围的核分布。
        ang <- seq(0,2*pi,length.out=13)
        mid(v0[1]+1.05*cos(ang),v0[2]+1.05*sin(ang),names[j],8.7,white,"bold")
        mid(v0[1],v0[2],names[j],8.7,ink,"bold")
        taken <- rbind(taken,v0)
      }
    }
    axes <- function(x,y) {
      line(x,y,x+23,y,subtle,1.1);line(x,y,x,y-23,subtle,1.1)
      tx(x+11,y+6,"UMAP 1",6.6,subtle,"plain","centre")
      tx(x-6,y-11,"UMAP 2",6.6,subtle,"plain","centre",90)
    }
    A <- function() {
      title("A","Published microglial states","Sun / ROSMAP atlas   |   66,594 PFC nuclei, 423 donors")
      a <- cloud("A",xy,1,35,300,213,pals[p$state],.54)
      tags(a,p$state,sc,302,35,247)
      axes(11,65)
    }
    B <- function() {
      title("B","PFC reanalysis without panel genes",
            sprintf("2,000 variable genes   |   30 PCs   |   %d Leiden clusters",length(cc)))
      a <- cloud("B",layout2,1,35,300,213,palc[com],.54)
      tags(a,com,cc,302,35,247)
      axes(11,240)
    }
    C <- function() {
      title("C","Published states across Leiden clusters",
            sprintf("Row percentages   |   Adjusted Rand index %.3f",new$qs$ARI_to_MG[2]))
      step <- 309/length(cc)
      xx <- 33+step*(seq_along(cc)-.5)
      yy <- 54+12*(seq_along(sc)-1)
      box(xx,35,step-1.35,3,palc)
      mid(xx,43,cc,min(7.6,step/2.15),ink,"bold")
      for(i in seq_along(sc)) {
        box(2,yy[i],3,10.8,pals[i]); tx(7,yy[i],sc[i],7.9,ink,"bold")
        z <- freq[i,]
        box(xx,yy[i],step-.94,11.2,hm[1+round(100*z)])
        show <- which(z>=.05)
        if(length(show)) mid(xx[show],yy[i],sprintf("%.0f",100*z[show]),min(7.75,step/1.9),
                             ifelse(z[show]>.48,white,ink),"bold")
      }
      tx(0,201,"Values shown from 5%",8,subtle)
      stripe(144,199,hm,116)
      mid(c(144,202,260),208,c("0","50","100%"),7.3,subtle)
      tx(340,201,"Row share",7.7,subtle,"plain","right")
    }
    D <- function() {
      title("D","Principal components and depth",
            sprintf("PCs 1-30 explain %.2f%% of standardized variance.",qc$cumulative_pct[30]))
      xx <- function(i) 26+(i-1)*4.44
      ticks <- c(1,10,20,30,40,50)
      xm <- xx(seq_len(50))
      ymax <- max(1,ceiling(max(qc$variance_pct)*2)/2)
      y <- function(v) 101-53*v/ymax
      tx(1,38,"Variance per PC (%)",8.3,ink,"bold")
      for(h in c(0,.5,1)*ymax) {
        line(23,y(h),247,y(h),hair,.6)
        tx(18,y(h),formatC(h,digits=1,format="f"),7.2,subtle,"plain","right")
      }
      v <- qc$variance_pct
      box(xm,(y(v)+101)/2,3.2,101-y(v),ifelse(seq_along(xm)<=30,teal,"#ADC1CE"))
      mid(xx(ticks),108,ticks,7.25,subtle)
      tx(1,122,"Spearman correlation with total counts",8.2,ink,"bold")
      v <- qc$spearman_depth
      y2 <- function(a) 157-26*a
      for(h in c(-1,0,1)) {
        line(23,y2(h),247,y2(h),if(h==0)subtle else hair,if(h==0).8 else .6)
        tx(18,y2(h),as.character(h),7.2,subtle,"plain","right")
      }
      box(xm,(y2(v)+157)/2,3.2,abs(157-y2(v)),ifelse(v<0,blue,orange))
      mid(xx(ticks),190,ticks,7.2,subtle)
      mid(135,204,"Principal component",8,subtle)
    }
    E <- function() {
      title("E","Published marker expression by state")
      tx(0,24,"Two non-panel markers per state in source order",8.3,subtle)
      tx(286,8,"Detected",8.2,subtle)
      dot(c(336,372,411),8,5.2*sqrt(c(.1,.5,.9)),"#527394")
      tx(c(341,379,419),8,c("10%","50%","90%"),7.6,subtle)
      tx(453,8,"Mean z",8,subtle)
      stripe(497,8,dz,108)
      mid(c(497,551,605),18,c("-2","0","2"),7.5,subtle)
      xx <- 173+(0:23)*18.7
      yy <- 82+(0:11)*12.6
      for(j in seq_along(sc)) {
        u <- c(2*j-1,2*j)
        box(mean(xx[u]),72,36.2,2.7,pals[j])
        for(k in u) tx(xx[k]-2,68,data$sel[k],8.15,ink,"italic","left",52)
        if(j%%2==0) box(305,yy[j],610,12.3,"#F5F8FA")
      }
      tx(0,68,"State",8.2,subtle,"bold")
      tx(153,68,"Nuclei",8.2,subtle,"bold","right")
      for(j in seq_along(sc)) {
        box(2,yy[j],3,11,pals[j]);tx(7,yy[j],sc[j],8.0,ink,"bold")
        tx(35,yy[j],label[j],7.95,ink)
        tx(153,yy[j],fmt(nmg[j]),7.85,subtle,"plain","right")
        z <- data$z[data$sel,j]
        colors <- dz[1+round((pmax(-2,pmin(2,z))+2)*25)]
        rr <- sqrt(data$det[data$sel,j])*5.2
        dot(xx,yy[j],rr,colors,"#728699",.35)
      }
      line(160,76,160,yy[12]+6,hair,.8)
      for(j in seq(2,22,2))line(xx[j]+9.35,76,xx[j]+9.35,yy[12]+6,hair,.6)
    }
    Fp <- function() {
      title("F","Detection of candidate genes on the PFC embedding")
      tx(415,8,"Raw count",8.25,subtle)
      dot(c(476,528),8,3,c("#DCE4EB",teal))
      tx(c(484,536),8,c("Zero","Positive"),8.1,subtle)
      for(j in seq_along(core)) {
        pos <- data$pos[j,]
        x0 <- (j-1)*123
        mid(x0+60,27,core[j],9.7,ink,"bold.italic")
        cloud(paste0("g",j),layout2,x0,35,119,94,ifelse(pos,teal,"#DCE4EB"),.30,
              perm[order(pos[perm])])
        mid(x0+60,138,sprintf("%s  (%.1f%%)",fmt(sum(pos)),100*mean(pos)),8.3,ink)
      }
    }
    atlas <- function() {
      tx(0,8,"Published states on the newly fitted PFC embedding",13,ink,"bold")
      tx(0,26,"All facets use the same coordinates. Colored nuclei carry the indicated Sun annotation.",9,subtle)
      for(i in seq_along(sc)) {
        x <- ((i-1)%%3)*207; y <- 50+((i-1)%/%3)*178
        pos <- p$state==sc[i]
        line(x,y-10,x+196,y-10,hair,.7)
        dot(x+4,y,3.1,pals[i]);tx(x+11,y,sc[i],9,ink,"bold")
        tx(x+42,y,label[i],8.7,ink)
        tx(x+196,y,fmt(nmg[i]),8.4,subtle,"plain","right")
        cloud(paste0("atlas",i),layout2,x+1,y+8,193,149,
              ifelse(pos,pals[i],"#E1E8ED"),.39,perm[order(pos[perm])])
      }
    }
    views <- list(A=A,B=B,C=C,D=D,E=E,F=Fp,Atlas=atlas)
    dims <- rbind(A=c(302,253),B=c(302,253),C=c(345,215),D=c(251,215),
                  E=c(612,228),F=c(612,146),Atlas=c(612,748))
    offsets <- rbind(A=c(0,0),B=c(310,0),C=c(0,265),D=c(361,265),E=c(0,492),F=c(0,733))
    draw <- function(sel) {
      grid::grid.newpage()
      if(sel=="All") {
        grid::pushViewport(grid::viewport(x=points(13),y=grid::unit(1,"npc")-points(12),
              just=c("left","top"),width=points(612),height=points(879),xscale=c(0,612),yscale=c(879,0)))
        line(0,c(258,485,726),612,c(258,485,726),"#C6D6DF",.88)
        grid::popViewport()
      }
      for(k in if(sel=="All") LETTERS[1:6] else sel) {
        off <- if(sel=="All") offsets[k,] else c(0,0)
        size <- dims[k,]
        grid::pushViewport(grid::viewport(x=points(13+off[1]),y=grid::unit(1,"npc")-points(12+off[2]),
          just=c("left","top"),width=points(size[1]),height=points(size[2]),
          xscale=c(0,size[1]),yscale=c(size[2],0),clip="off"))
        views[[k]]()
        grid::popViewport()
      }
    }
    render <- function(sel,fmt) {
      wh <- ((if(sel=="All")c(612,879) else dims[sel,])+c(26,24))/72
      nm <- if(sel=="All")"FigureS1A-F" else if(sel=="Atlas")"PFC_State_Atlas" else paste0("FigureS1",sel)
      fn <- file.path(fig,paste0(nm,switch(fmt,pdf=".pdf",png="_300dpi.png",tiff="_600dpi.tiff")))
      if(fmt=="pdf") {
        if(capabilities("cairo")) grDevices::cairo_pdf(fn,width=wh[1],height=wh[2],family="sans",bg="white")
        else grDevices::pdf(fn,width=wh[1],height=wh[2],useDingbats=FALSE,bg="white")
      } else {
        args <- list(filename=fn,width=wh[1],height=wh[2],res=if(fmt=="png")300 else 600,
                     units="in",bg="white")
        if(capabilities("cairo"))args$type <- "cairo"
        if(fmt=="tiff")args$compression <- "lzw"
        do.call(if(fmt=="png")grDevices::png else grDevices::tiff,args)
      }
      tryCatch(draw(sel),finally=grDevices::dev.off())
      check(file.exists(fn) && file.size(fn)>1000,"绘图失败 ",fn)
    }
    for(sel in c("All",names(views))) {
      logmsg("导出 ",sel)
      for(fmt in c("pdf","png","tiff")) render(sel,fmt)
    }

    # 交互版只导出两套投影中各组的网格计数及交叉表，不输出逐核链接。
    array_js <- function(x) paste0("[",paste(x,collapse=","),"]")
    string_js <- function(x) array_js(encodeString(unname(x),quote='"'))
    raster_js <- function(proj) {
      z <- floor(frame(proj,0,0,224,200))
      cells <- as.integer(z[,1]+224L*z[,2])
      stopifnot(all(cells>=0L & cells<44800L))
      pack <- function(k) {
        v <- tabulate(cells[k]+1L,44800L)
        w <- which(v>0)
        array_js(as.vector(rbind(w-1L,v[w])))
      }
      array_js(c(pack(seq_len(nrow(p))),vapply(sc,function(s)pack(p$state==s),""),
                 vapply(cc,function(s)pack(com==s),"")))
    }
    payload <- paste0('{"keys":',array_js(c(string_js(sc),string_js(cc))),
             ',"labels":',string_js(label),',"col":',array_js(c(string_js(pals),string_js(palc))),
             ',"mat":',array_js(vapply(seq_along(sc),function(i)array_js(G[i,]),"")),
             ',"ari":"',sprintf("%.3f",new$qs$ARI_to_MG[2]),'","depth":"',sprintf("%.2f",abs(qc$spearman_depth[1])),
             '","ref":',raster_js(xy),',"re":',raster_js(layout2),'}')
    html <- c(
      "<!doctype html>",
      "<html lang=\"zh-CN\"><head><meta charset=\"UTF-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">",
      "<title>AD9 · 前额叶小胶质细胞图谱</title>",
      "<style>",
      "*{box-sizing:border-box}body{margin:0;background:#f2f6f8;color:#132d46;font:15px/1.55 system-ui,\"Microsoft Yahei\",sans-serif}",
      "main{max-width:1310px;margin:auto;padding:25px 3vw}h1{font-size:clamp(22px,3vw,31px);margin:4px 0 4px;font-weight:710;letter-spacing:.01em}",
      "p{margin:4px 0 10px;color:#486176}small,.k{font-size:12px;color:#426178}.k{color:#007974;font-weight:bold;letter-spacing:.12em}",
      "header,.toolbar,.switch{display:flex;align-items:center;flex-wrap:wrap;justify-content:space-between;gap:10px}header{margin-bottom:12px}",
      "button,select{border:1px solid #cad7e0;background:white;border-radius:6px;color:inherit;padding:7px 12px;font:inherit;cursor:pointer}",
      "button:hover{background:#e2f2ee}button[aria-pressed=true]{background:#075f62;color:white;border-color:#075f62}button:focus-visible,select:focus-visible{outline:3px solid #d79132}",
      ".toolbar{padding:12px 0;border-top:1px solid #cad7df}select{max-width:100%;min-width:225px;height:40px;line-height:22px;padding:4px 12px;font-weight:600}",
      ".content{display:grid;grid-template-columns:1fr 1fr minmax(225px,.69fr);gap:10px;margin:10px 0}",
      "article,aside{border:1px solid #dee8ed;background:white;padding:15px 16px;border-radius:9px;min-width:0}",
      "h2{font-size:17px;margin:0 0 2px}canvas{width:100%;height:auto;display:block;margin:10px auto;aspect-ratio:1.12}",
      "aside h2{margin-bottom:3px}#bars{margin-top:6px}.bar{display:grid;grid-template-columns:42px 1fr 54px;gap:6px;align-items:center;border:none;padding:2px 3px;width:100%;font-size:13px;text-align:left;font-variant-numeric:tabular-nums}",
      ".track{height:8px;background:#eef3f5;border-radius:2px;overflow:hidden}.track i{height:100%;display:block}.val{text-align:right}",
      "#summary{padding:9px 13px;border-left:4px solid #098477;background:#e3f2ee;font-size:15px;margin:4px 0 9px}#summary strong{font-size:18px}",
      ".key{display:inline-block;width:9px;height:9px;border-radius:50%;margin-right:6px}.foot{font-size:13px;max-width:960px;margin:12px 0}",
      "@media(max-width:950px){.content{grid-template-columns:1fr 1fr}aside{grid-column:span 2}#bars{display:grid;grid-template-columns:1fr 1fr;gap:0 18px}}",
      "@media(max-width:600px){.content{display:block}article,aside{margin-bottom:11px}.switch{gap:5px}#bars{grid-template-columns:1fr}button,select{font-size:13px}main{padding:15px}}",
      "select{appearance:none;-webkit-appearance:none;background:linear-gradient(45deg,transparent 50%,#426178 50%) right 15px center/5px 5px no-repeat,linear-gradient(135deg,#426178 50%,transparent 50%) right 10px center/5px 5px no-repeat,#fff;padding:0 28px 0 12px;height:42px;line-height:normal;font:600 15px Arial,sans-serif;color:#122f47;cursor:pointer}</style></head>",
      "<body><main><header><div><div class=\"k\">AD9 &nbsp; / &nbsp; SUN · ROSMAP &nbsp; / &nbsp; FIGURE S1</div><h1>前额叶小胶质细胞图谱</h1>",
      "<p>选择一个状态或聚类，查看同一群细胞核在两张图中的位置。点击右侧条形可反向查看。</p></div>",
      "<div><b>66,594</b> 个细胞核 &nbsp; · &nbsp; <b>423</b> 位供体</div></header>",
      "<div class=\"toolbar\"><div class=\"switch\"><button id=\"mg\" type=\"button\">作者状态</button><button id=\"cl\" type=\"button\">新聚类</button><select id=\"select\" aria-label=\"选择细胞群\"></select></div><button id=\"reset\">重置到 MG2</button></div>",
      "<div id=\"summary\" aria-live=\"polite\"></div>",
      "<section class=\"content\">",
      "<article><h2>作者 UMAP</h2><small>六脑区参考坐标中保留前额叶细胞核</small><canvas id=\"aa\" width=\"896\" height=\"800\"></canvas><small>原始注释来自 Sun 等人的 12 个状态。</small></article>",
      "<article><h2>重新计算的 UMAP</h2><small>前额叶 · 2,000 个高变基因 · 排除目标面板</small><canvas id=\"bb\" width=\"896\" height=\"800\"></canvas><small>使用 30 个主成分建图，Leiden 分辨率为 1.0。</small></article>",
      "<aside><h2 id=\"direction\"></h2><small>分母为当前选中的细胞核</small><div id=\"bars\"></div></aside></section>",
      "<p class=\"foot\" id=\"hint\"></p><p class=\"foot\">两个坐标系分别计算，轴的方向和间距不能跨图比较。图层用网格汇总显示，颜色深浅随局部高亮核数变化。条形按精确计数计算。同一批细胞核用于两种分组，结果仅供探索。此页可离线使用。</p>",
      "</main><script>",
      "const d=__PAYLOAD__;",
      "const $=x=>document.getElementById(x), n=x=>x.toLocaleString('en-US');",
      "let kind=0,index=2;",
      "function paint(el,layer,id,col){",
      " const c=$(el),ctx=c.getContext('2d');ctx.clearRect(0,0,c.width,c.height);",
      " function dots(pairs,color,base){",
      "  ctx.fillStyle=color;",
      "  for(let i=0;i<pairs.length;i+=2){",
      "    const k=pairs[i],a=pairs[i+1],x=4*(k%224)+2,y=4*Math.floor(k/224)+2;",
      "    ctx.globalAlpha=base?0.83:Math.min(.97,.48+.22*Math.log2(a));",
      "    ctx.beginPath();ctx.arc(x,y,base?2.6:2.95,0,2*Math.PI);ctx.fill()",
      "  }",
      " }",
      " dots(layer[0],\"#dbe5eb\",true);dots(layer[id+1],col,false);ctx.globalAlpha=1",
      "}",
      "function update(){",
      " const a=d.keys[kind],b=d.keys[1-kind],id=kind===0?index:d.keys[0].length+index;",
      " const name=a[index],color=d.col[kind][index];",
      " const counts=kind===0?d.mat[index]:d.mat.map(r=>r[index]),total=counts.reduce((s,x)=>s+x,0);",
      " const leaders=counts.map((x,i)=>i).sort((x,y)=>counts[y]-counts[x]);",
      " $('summary').innerHTML='<span class=\"key\" style=\"background:'+color+'\"></span><strong>'+name+'</strong>　'+n(total)+' 个核　·　其中 '+n(counts[leaders[0]])+' 个属于 '+b[leaders[0]]+'（'+(100*counts[leaders[0]]/total).toFixed(1)+'%）';",
      " paint('aa',d.ref,id,color);paint('bb',d.re,id,color);",
      " $('bars').replaceChildren();$('direction').textContent=kind===0?'在新簇中的分布':'作者状态构成';",
      " for(const j of leaders){",
      "   const q=counts[j],v=100*q/total,bar=document.createElement('button');",
      "   bar.className='bar';bar.title=n(q)+' / '+n(total);bar.onclick=()=>choose(1-kind,j);",
      "   bar.innerHTML='<b>'+b[j]+'</b><span class=\"track\"><i style=\"width:'+v+'%;background:'+d.col[1-kind][j]+'\"></i></span><span class=\"val\">'+(v>0&&v<.1?'&lt;0.1':v.toFixed(1))+'%</span>';",
      "   $('bars').appendChild(bar)",
      " }",
      " $('hint').textContent='本次分组与作者状态的调整兰德指数为 '+d.ari+'。PC1 与每核总计数的 Spearman 相关系数绝对值为 '+d.depth+'。应结合测序深度解读新簇。'",
      "}",
      "function choose(k,i){",
      " kind=k;index=i;",
      " $('mg').setAttribute('aria-pressed',String(!k));$('cl').setAttribute('aria-pressed',String(!!k));",
      " $('select').replaceChildren(...d.keys[k].map((v,j)=>new Option(v+(k?'':'  ·  '+d.labels[j]),j)));",
      " $('select').value=String(i);update()",
      "}",
      "$('mg').onclick=()=>choose(0,2);$('cl').onclick=()=>choose(1,0);$('reset').onclick=()=>choose(0,2);",
      "$('select').onchange=e=>{index=Number(e.target.value);update()};choose(0,2)",
      "</script></body></html>")
    html[html=="const d=__PAYLOAD__;"] <- paste0("const d=",payload,";")
    writeLines(enc2utf8(html),file.path(share,"PFC_State_Explorer.html"),useBytes=TRUE)

    # ---------- 生成论文补图图注、方法及描述性结果 ----------
    ari <- new$qs$ARI_to_MG[2]
    main_number <- length(cc)
    source_site <- "https://compbio.mit.edu/microglia_states/"
    article <- "Sun et al., Cell (2023). https://doi.org/10.1016/j.cell.2023.08.037"
    leg <- c("Figure S1. Microglial state annotations and panel-excluded clustering of prefrontal nuclei.","",
      "A  Published UMAP coordinates from the Sun / ROSMAP six-region atlas restricted to 66,594 prefrontal microglial nuclei from 423 donors. Colors and MG labels indicate the published states. MG9, a brain-associated macrophage annotation, is outside this microglial subset.","",
      sprintf(paste("B  UMAP refitted using the same prefrontal nuclei after excluding the target panel.",
       "Colors indicate %d Leiden communities derived from the graph in principal component space (resolution 1.0).",
       "Cluster numbers follow decreasing size. Coordinates were fitted separately in A and B, so axis values and orientations are specific to each map."),main_number),"",
      sprintf(paste("C  Distribution of each published MG state across the new communities (adjusted Rand index %.3f).",
       "Rows sum to 100%% before rounding. All cells are shaded. Values of at least 5%% are printed. Color strips identify states and clusters in A and B."),ari),"",
      "D  Explained variance of the first 50 principal components (PCs) and Spearman correlations with the total count per nucleus. The first 30 PCs, indicated in teal in the upper plot, were used to construct the graph. PC signs may reverse between implementations.","",
      "E  Two markers per published state, selected in the original list order after excluding panel genes, absent features and repeated selections. Bubble area encodes the fraction of nuclei with a positive raw count. Color shows gene-wise z scores of mean normalized expression across the 12 states, clipped at -2 and 2. Marker stripes indicate source states. These are within-dataset summaries.","",
      "F  Detection of KMO, KYNU, HAAO, QPRT and NAMPT projected onto the embedding in B. Teal indicates at least one count. Numbers give positive nuclei and percentages of all 66,594 nuclei. No smoothing or imputation was used.","",
      "All maps describe nuclear profiles. No disease effect was estimated. The original state assignments and donor-level eligibility criteria were retained for Result 1.","",article,source_site)
    writeLines(leg,file.path(share,"FigureS1_Legend_EN.txt"))
    meth <- c("Supplementary methods. PFC state visualization and clustering sensitivity analysis","",
      paste("We matched published two-dimensional UMAP coordinates to the 152,459 microglial identifiers by exact cell ID.",
            "For all panels, we restricted the display to donor-linked prefrontal cortex (PFC) nuclei.",
            "We checked all 423 donor-by-state count profiles against the completed Result 1 run.",
            "The MIN20 and MIN50 thresholds govern donor-level expression analyses. They were not used to remove individual nuclei from this descriptive display."),"",
      paste("For the new embedding, we excluded all 49 features present from the 50-gene panel, including their contribution to library totals. CTSD was absent.",
            "We applied log1p transformation after scaling each remaining profile to 10,000 counts.",
            "We considered non-mitochondrial genes detected in at least 1% of nuclei and divided them into 20 approximately equal-sized bins by mean expression.",
            "We ranked log variance-to-mean ratios standardized within each bin and retained the top 2,000 features.",
            "Gene means within each of 15 recorded batches were subtracted, followed by gene-wise standardization using the pooled residual sum of squares divided by n - 1.",
            "PCA used the leading eigenvectors of the residual correlation matrix. Neither donor diagnosis nor the published state assignments guided feature selection, PCA or clustering."),"",
      paste("Using the first 30 PCs, we constructed a cosine-neighbor graph with uwot (n_neighbors 30, Annoy with 50 trees, search_k 3000).",
            "UMAP used spectral initialization, min_dist 0.3, spread 1 and 200 optimization epochs.",
            "We applied Leiden modularity optimization to the symmetrized fuzzy graph, excluding loops, with four iterations at each resolution.",
            "The main resolution was 1.0. Resolutions 0.5 and 1.5 assessed sensitivity. We retained the main resolution independently of agreement with published labels.",
            "We compared partitions using the adjusted Rand index and state-by-cluster cross-tabulations.",
            "Spearman correlations with per-nucleus total counts and detected features were used for technical diagnostics.",
            "Batch centering does not ensure removal of all technical or donor effects."),"",
      paste("For the marker summary we used the complete original library size for each nucleus and averaged log1p counts per 10,000 within each state.",
            "Gene-specific z scores used the unweighted mean and sample standard deviation of the 12 state means.",
            "Raw detection rates use all nuclei within each state. Dot sizes describe prevalence at the nuclear level.",
            "Nuclei were not used as independent biological replicates. Published labels and de novo clusters derive from the same cohort.",
            "Candidate exclusion applies to the new embedding only. NAMPT and KYNU occur in some of the original author marker lists.",
            "The five gene maps are descriptive and do not change the eligibility of donor-level comparisons."),"",
      paste("Software",R.version.string,paste(names(versions),versions,collapse=", ")),
      paste("Seeds for PCA, UMAP and Leiden",paste(seed+0:2,collapse=", ")),
      "Centroid labels are positioned at coordinate-wise medians with collision avoidance.",
      "UMAP points are rasterized at 600 dpi for manageable PDF size. Labels, bars, heatmap tiles and marker bubbles remain vector graphics.",
      article,source_site,src,paste("Source coordinate table MD5",refhash))
    writeLines(meth,file.path(share,"FigureS1_Methods_EN.txt"))
    leading <- function(s) {
      j <- which.max(freq[s,])
      sprintf("%s accounted for %s of %s %s nuclei (%.1f%%)",cc[j],fmt(G[s,j]),fmt(nmg[s]),s,100*freq[s,j])
    }
    results <- c("Supplementary results. Correspondence between published states and PFC clusters","",
      sprintf(paste("The panel-excluded analysis identified %d clusters among 66,594 prefrontal nuclei at resolution 1.0.",
         "The adjusted Rand index relative to the 12 published microglial states was %.3f.",
         "%s. The largest share for MG0 was %.1f%% (%s)."),
         main_number,ari,leading("MG2"),max(freq["MG0",])*100,cc[which.max(freq["MG0",])]),
      sprintf(paste("Resolutions 0.5 and 1.5 yielded %d and %d clusters, respectively (adjusted Rand indices %.3f and %.3f).",
         "The first 30 PCs explained %.2f%% of standardized variance. Absolute Spearman correlations with total counts were %.2f for PC1 and %.2f for PC2."),
         new$qs$communities[1],new$qs$communities[3],new$qs$ARI_to_MG[1],new$qs$ARI_to_MG[3],
         qc$cumulative_pct[30],abs(qc$spearman_depth[1]),abs(qc$spearman_depth[2])))
    writeLines(results,file.path(share,"FigureS1_Results_EN.txt"))
    note <- c("AD9  |  Figure S1  |  解读说明","",
      paste0("输入目录为 ",basename(pick),"。结果与主图共用 66,594 个前额叶核、423 位供体。"),
      "A 保留 Sun 团队的坐标与 12 个状态。B 在排除候选面板后重新做 PCA、UMAP 和 Leiden，编号按本次簇大小排列。",
      sprintf("主分辨率 1.0 产生 %d 簇，与作者分组的调整兰德指数为 %.3f。请用 C 图读行百分比，不按图形位置配对。",main_number,ari),
      sprintf("PC1、PC2 与每核总计数的相关系数绝对值为 %.2f、%.2f。解读时注意测序深度。",abs(qc$spearman_depth[1]),abs(qc$spearman_depth[2])),
      "D 为技术诊断。E 为作者状态的标记表达。F 为新坐标上的原始计数检出，未做平滑或插补。",
      "本分析在相同数据中检验聚类对分析方法的敏感性。保留 Result 1 的作者标签、供体门槛和表达筛选结论。",
      "交互图可本地离线打开。选择状态或簇后，条形图切换分母。坐标网格仅供显示，数值来自完整交叉表。",
      "如软件版本不同，近邻图和坐标可能出现差别。请以本次运行自动生成的统计表和图注为准。",
      "Local 和 checkpoints 内含逐核数据，仅用于本地复算。Share 中仅含图、汇总表、交互图和说明。")
    writeLines(enc2utf8(note),file.path(share,"Readme_CN.txt"),useBytes=TRUE)
    writeLines(capture.output(sessionInfo()),file.path(share,"R_sessionInfo.txt"))
    check(length(list.files(fig))==24,"绘图文件数不完整。")
    pack <- function() {
      old <- setwd(share); on.exit(setwd(old),add=TRUE)
      items <- list.files(".",recursive=TRUE)
      dest <- file.path(run,"FigureS1_Share.zip")
      if(requireNamespace("zip",quietly=TRUE)) {
        zip::zipr(dest,files=items,mode="mirror")
      } else if(nzchar(Sys.which("zip"))) {
        utils::zip(dest,items,flags="-q")
      } else return(FALSE)
      z <- utils::unzip(dest,list=TRUE)$Name
      setequal(z[!grepl("/$",z)],items)
    }
    ready <- tryCatch(pack(),error=function(e)FALSE)
    if(!ready) logmsg("自动压缩不可用，请直接使用 Share 目录。")
    writeLines("FIGURE_S1_COMPLETE",file.path(run,"COMPLETE.txt"))
    logmsg("Figure S1 已完成。图件、分面图、交互图和统计表位于 ",share)
    invisible(run)
  }
  tryCatch(main(),error=function(e){
    logmsg("未完成 | ",conditionMessage(e))
    writeLines(conditionMessage(e),file.path(run,"ERROR.txt"))
    stop(conditionMessage(e),call.=FALSE)
  })
})
