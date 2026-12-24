# AD9 | Upstream analysis source. Original figure numbers are local to this step.
# AD9  |  Result 1  |  Figure Finalization v3.4
# 保存至 E:/AD9/，在 R 或 RStudio 中运行以下命令
# source("E:/AD9/Result1_Figure_Finalization_v3.4.R", encoding = "UTF-8")
# 输出在 E:/AD9/14F_Result1_Figures_v3.4/<时间戳_进程号>/。每次运行新建目录。
# 仅重绘已有结果，不拟合新聚类，不进行疾病效应检验。默认离线运行。
#   Sys.setenv(AD9_ROOT="E:/AD9")                   # 切换项目根目录
#   Sys.setenv(AD9_R1_RUN="...路径...", AD9_S1_RUN="...路径...")
# 同时指定两个时间戳目录才会从自己的 v3.1 结果及 checkpoints 重建点层。
# 图中 12 个面板仅重排版，组合图无页眉，使用与 Figure 2 相同的 510 × 478 pt。
# 主目录输出大写 A–F 组合图。Lowercase 目录附小写 a–f 版。
# 图形来源和复核信息见 SourceData、Panel_index.csv 和 Run_info.txt。
local({
  render_result1 <- function() {
  if (getRversion() < "4.2.0") stop("Use R 4.2 or later.")
  if (!all(capabilities(c("png","tiff","cairo")))) stop("PNG, TIFF and Cairo graphics support are required.")
  root <- Sys.getenv("AD9_ROOT","E:/AD9")
  if(!dir.exists(root)) stop("Project directory not found: ",root)
  r <- Sys.getenv("AD9_R1_RUN"); s <- Sys.getenv("AD9_S1_RUN")
  if (xor(nzchar(r),nzchar(s))) stop("Supply BOTH run paths or neither.")
  output_parent <- file.path(root,"14F_Result1_Figures_v3.4")
  out <- file.path(output_parent,paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid()))
  if(file.exists(out)) out <- tempfile("run_",output_parent)
  if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Cannot create output folder: ",out)
  message("Result 1 v3.4  |  ",out)
  td <- file.path(out,"SourceData"); dir.create(td)
  check <- function(x,...){if(!isTRUE(x))stop(...,call.=FALSE)}
  core <- c("KMO","KYNU","HAAO","QPRT","NAMPT")
  sc <- paste0("MG",c(0:8,10:12))
  cc <- sprintf("C%02d",1:13)
  groups <- c("nonAD","earlyAD","lateAD")
  scopes <- c("All","Paired_MG0","Paired_MG2")
  ink <- "#152D44"; subtle <- "#465E70"; hair <- "#D3DFE6"; teal <- "#007672"
  orange <- "#C05024"; blue <- "#285EA5"; white <- "#FFFFFF"; gray <- "#607B8C"
  pals <- setNames(c(blue,"#36A28A",orange,"#7F5CAA","#D99B1F","#BC3675",
                       "#568834","#2D405D","#0D9FC1","#983E30","#B07BBD","#86714F"),sc)
  palc <- setNames(c("#227E82","#D47343","#4F66B0","#C44974","#8EA636","#8E62A8",
       "#E6A12D","#2A9EC2","#784E40","#C479B9","#5B7853","#465577","#B33432"),cc)
  fmt <- function(x) formatC(x,format="d",big.mark=",")
  # 将已拟合的二维坐标转为等比例的 600 dpi 点层，不压缩横纵比，不删除离群点。
  # 仅保留图层和标签锚点，避免在快照中储存细胞条码、供体编号或逐核坐标表。
  W <- 628; widthmm <- 184; fac <- widthmm/25.4*72/W  # 原始点图栅格的固有尺寸
  cloud_data <- function(xy,w,h,col,rad,ord,group=NULL,lv=NULL,pos=NULL) {
    rx <- range(xy[,1]); ry <- range(xy[,2]); scale <- .965*min(w/diff(rx),h/diff(ry))
    ax <- cbind(w/2+(xy[,1]-mean(rx))*scale,h/2-(xy[,2]-mean(ry))*scale)
    dpi <- 600*fac/72
    ww <- round(w*dpi); hh <- round(h*dpi)
    xx <- round(ax[,1]*ww/w); yy <- round(ax[,2]*hh/h)
    k <- round(rad*dpi)
    stopifnot(min(xx)>k,max(xx)+k<=ww,min(yy)>k,max(yy)+k<=hh)
    ix <- expand.grid(a=-k:k,b=-k:k)
    ix <- ix[ix$a^2+ix$b^2<=(rad*dpi+.27)^2,]
    ix <- ix[order(ix$a^2+ix$b^2,decreasing=TRUE),]
    canvas <- matrix(as.raw(0),hh,ww)
    pal <- unique(c(white,unname(col)))
    code <- as.raw(match(col,pal)-1L); base <- yy+(xx-1L)*hh; sh <- ix$a*hh+ix$b
    # Two-pass candidate maps. Undetected nuclei first, detected nuclei last.
    for(ids in if(is.null(pos)) list(ord) else list(ord[!pos[ord]],ord[pos[ord]])) {
      a <- base[ids]; b <- code[ids]
      for(off in sh) canvas[a+off] <- b
    }
    anchors <- if(!is.null(lv)) t(vapply(lv,function(u)apply(ax[group==u,,drop=FALSE],2,median),numeric(2)))
    list(image=canvas,pal=pal,w=w,h=h,anchor=anchors)
  }
  build <- function(r,s) {
    rd <- function(...) read.csv(file.path(...),check.names=FALSE,stringsAsFactors=FALSE)
    rt <- file.path(r,"Share","Tables"); st <- file.path(s,"Share","Tables")
    p <- rd(s,"Local","Nucleus_coordinates_and_clusters.csv")
    z <- rd(r,"Local","PFC_donor_counts.csv")
    e <- rd(r,"Local","Fig1E_nonAD_paired_MIN20.csv")
    raw1 <- c("Fig1A_flow","Fig1BC_donor_coverage","Fig1D_detection","Fig1E_paired_summary",
              "Panel50_filterByExpr","Panel50_definition_and_marker_overlap","Branch_eligibility",
              "Result2_3_expression_gates","Input_manifest")
    raw2 <- c("Reference_states","State_by_cluster","Leiden_resolution_check","PCA_diagnostics",
              "Displayed_marker_bubbles","Marker_key","Target_detection","Panel_exclusion","Result1_input_manifest")
    tabs <- c(setNames(lapply(raw1,function(x)rd(rt,paste0(x,".csv"))),raw1),
              setNames(lapply(raw2,function(x)rd(st,paste0(x,".csv"))),raw2))
    stopifnot(identical(tabs$Input_manifest,tabs$Result1_input_manifest),nrow(tabs$Input_manifest)==7L,
      nrow(p)==66594L,!anyDuplicated(p$cell_id),nrow(z)==423L,!anyDuplicated(z$subject_id),
      nrow(e)==280L,all(e$diagnosis=="nonAD"), all(abs(e$MG2-e$MG0-e$delta_MG2_minus_MG0)<1e-10),
      all(p$group==z$diagnosis[match(p$subject_id,z$subject_id)]))
    cnt <- table(factor(p$subject_id,levels=z$subject_id),factor(p$state,levels=sc))
    stopifnot(all(cnt==as.matrix(z[,sc])),all(rowSums(cnt)==z$All),sum(z$All)==66594,
              all(z$All==rowSums(z[,sc])),all(z$diagnosis%in%groups))
    b <- tabs$Fig1BC_donor_coverage
    for(i in seq_len(nrow(b))) {
      wh <- z$diagnosis==b$group[i] | b$group[i]=="All"
      ok <- z[[b$state[i]]]>=b$min_nuclei[i]
      if(b$paired_with[i]=="MG0") ok <- ok & z$MG0>=b$min_nuclei[i]
      stopifnot(sum(wh)==b$denominator[i],sum(wh&ok)==b$eligible[i],abs(b$pct[i]-100*mean(ok[wh]))<1e-8)
    }
    for(g in core) {
      d <- e[e$gene==g,]; who <- with(z,subject_id[diagnosis=="nonAD" & MG0>=20 & MG2>=20])
      stopifnot(length(who)==56,setequal(d$subject_id,who),nrow(d)==56,
                max(abs(d$MG2-d$MG0-d$delta_MG2_minus_MG0))<1e-10)
    }
    idx <- match(p$cell_id,colnames(a <- readRDS(file.path(dirname(s),"checkpoints","PFC_PCA.rds"))$x$pos))
    stopifnot(!anyNA(idx),!anyDuplicated(idx),ncol(a)==nrow(p))
    a <- a[core,idx,drop=FALSE]
    stopifnot(all(rowSums(a)==tabs$Target_detection$n_positive[match(core,tabs$Target_detection$gene)]))
    m <- tabs$State_by_cluster
    G <- table(factor(p$state,levels=sc),factor(p$r10,levels=cc))
    stopifnot(all(G[cbind(match(m$state,sc),match(m$cluster,cc))]==m$n),sum(G)==nrow(p))
    q <- readRDS(file.path(dirname(s),"checkpoints","PFC_graph.rds"))$x
    stopifnot(max(abs(q$layout-as.matrix(p[,c("new_x","new_y")])))<1e-7,all(q$lab$r10==p$r10))
    pc <- readRDS(file.path(s,"Local","PCA.rds"))
    stopifnot(identical(pc$cell_id,p$cell_id),
        max(abs(drop(cor(pc$PC,log1p(p$depth),method="spearman"))-tabs$PCA_diagnostics$spearman_depth))<1e-7)
    set.seed(20261296); ord <- sample.int(nrow(p)); xy <- as.matrix(p[,c("new_x","new_y")])
    maps <- list(A=cloud_data(as.matrix(p[,c("reference_x","reference_y")]),299,169,pals[p$state],.49,ord,p$state,sc),
                 B=cloud_data(xy,299,169,palc[p$r10],.49,ord,p$r10,cc))
    for(g in core) maps[[g]] <- cloud_data(xy,118,83,ifelse(a[g,],teal,"#DAE3EA"),.275,ord,pos=a[g,])
    # Eliminate donor keys, row labels and cross-gene row order from the plot snapshot.
    e <- do.call(rbind,lapply(core,function(g) {
      h <- e[e$gene==g,c("gene","MG0","MG2","counts_MG0","counts_MG2")]
      h$counts_MG0 <- h$counts_MG0>0; h$counts_MG2 <- h$counts_MG2>0
      h[sample.int(nrow(h)),]
    })); rownames(e) <- NULL
    list(id="AD9-R1-v3.3",tables=tabs,e=e,maps=maps,runs=basename(c(r,s)))
  }
  if(nzchar(r)) {
    x <- build(r,s)

    source_mode <- "Previously fitted local runs"
  } else {
    stop("Set AD9_R1_RUN and AD9_S1_RUN to the original local run directories.")
  }
  stopifnot(identical(x$id,"AD9-R1-v3.3"))
  tb <- x$tables; e <- x$e; maps <- x$maps
  # Legacy CSV names apply only to import. Export names match the new panel numbers.
  rename <- c(Fig1BC_donor_coverage="FigS1AB_donor_coverage",
              Fig1D_detection="FigS1F_detection",Fig1E_paired_summary="Fig1F_paired_summary",
              Target_detection="Fig1D_target_detection")
  names(tb)[match(names(rename),names(tb))] <- unname(rename)
  stopifnot(!anyDuplicated(names(tb)), nrow(tb$Input_manifest)==7L,
            identical(rownames(maps$A$anchor),sc),identical(rownames(maps$B$anchor),cc),
            identical(names(maps),c("A","B",core)))
  message("Input: ",source_mode)

  b <- tb$FigS1AB_donor_coverage; pd <- tb$FigS1F_detection; ref <- tb$Reference_states
  fil <- tb$Panel50_filterByExpr; f <- subset(fil,min_nuclei==20 & gene%in%core)
  f <- f[order(match(f$scope,scopes),match(f$gene,core)),]
  f$share_at_CPM_pct <- 100*f$n_CPM_pass/f$n
  stopifnot(identical(ref$state,sc),nrow(f)==15,all(f$pass==((f$n_CPM_pass>=f$required_n)&f$total_count>=15)),
     identical(f$n_CPM_pass,c(32L,377L,240L,95L,323L,1L,113L,7L,0L,24L,0L,106L,2L,0L,48L)),
     nrow(b)==192,nrow(pd)==50,identical(pd$gene[!pd$feature_present],"CTSD"),
     sum(ref$nuclei)==66594, nrow(e)==280,all(tb$Fig1D_target_detection$n_positive==pd$positive_nuclei[match(core,pd$gene)]),
     !any(tb$Panel_exclusion$used_in_PCA), !any(tb$Panel_exclusion$used_as_display_marker))
  getN <- function(state,h=20,paired=FALSE,grp="All") {
    a <- b[b$min_nuclei==h & b$state==state & b$paired_with==(if(paired) "MG0" else "None"),]
    stopifnot(!anyDuplicated(a$group),all(grp%in%a$group))
    a$eligible[match(grp,a$group)]
  }
  den <- b$denominator[match(groups,b$group)]
  pop <- rbind(den,getN("All",grp=groups),getN("MG2",20,TRUE,groups),getN("MG2",50,TRUE,groups))
  colnames(pop) <- groups
  stopifnot(all(rowSums(pop)==c(423,378,113,18)),all(pop[3,]==c(56,39,18)))
  tb$Fig1A_populations <- data.frame(population=c("PFC","All_MIN20","Paired_MIN20","Paired_MIN50"),pop,total=rowSums(pop),row.names=NULL)
  tb$Fig1E_expression_eligibility <- f
  dsum <- do.call(rbind,lapply(core,function(g) {
    a <- e[e$gene==g,]; delta <- a$MG2-a$MG0
    a0 <- tb$Fig1F_paired_summary
    for(v in c("MG0","MG2","delta_MG2_minus_MG0")) {
      refq <- a0[a0$gene==g & a0$min_nuclei==20 & a0$metric==v,c("Q1","median","Q3")]
      stopifnot(nrow(refq)==1L,max(abs(quantile(if(v%in%names(a)) a[[v]] else delta,c(.25,.5,.75))-unlist(refq)))<1e-7)
    }
    data.frame(gene=g,pairs=nrow(a),median_MG0=median(a$MG0),median_MG2=median(a$MG2),
               median_paired_delta=median(delta),n_higher_MG2=sum(delta>1e-8),n_lower_MG2=sum(delta< -1e-8),
               n_equal=sum(abs(delta)<=1e-8),pass_both=all(f$pass[f$gene==g & f$scope!="All"]))
  }))
  stopifnot(dsum$n_higher_MG2[5]==49,all(dsum$pass_both==c(FALSE,TRUE,FALSE,FALSE,TRUE)))
  tb$Fig1F_paired_differences <- dsum
  m <- tb$State_by_cluster
  freq <- matrix(NA_real_,12,13,dimnames=list(sc,cc))
  freq[cbind(match(m$state,sc),match(m$cluster,cc))] <- m$fraction_of_state
  qc <- tb$PCA_diagnostics; res <- tb$Leiden_resolution_check
  cross <- xtabs(n ~ state + cluster, data=m)[sc,cc]
  binom2 <- function(a) sum(a*(a-1)/2)
  ar <- binom2(rowSums(cross)); ac <- binom2(colSums(cross))
  chance <- ar*ac/binom2(sum(cross))
  ari <- (binom2(cross)-chance)/((ar+ac)/2-chance)
  stopifnot(max(abs(rowSums(freq)-1))<1e-8,round(res$ARI_to_MG[2],3)==.289,
       abs(ari-res$ARI_to_MG[2])<1e-8,all(rowSums(cross)==ref$nuclei),
       max(abs(prop.table(cross,1)-freq))<1e-7,
       identical(tb$Fig1D_target_detection$gene,core),
       all(round(qc$spearman_depth[1:2],3)==c(.595,.574)),round(qc$cumulative_pct[30],2)==6.43)
  # Broad display headings do not change the original M1 to M4 definitions.
  tb$FigS1F_display_key <- data.frame(gene=pd$gene,original_branch=pd$branch,
      display_band=rep(c("NAD+ biosynthesis","Kynurenine pathway and QPRT","NAD+ consumption",
        "Redox regulation","Microglial function and lysosomes"),c(8,9,8,11,14)),
      highlight=pd$gene%in%core)
  stopifnot(identical(pd$gene,tb$Panel50_definition_and_marker_overlap$gene),
            identical(tb$Input_manifest,tb$Result1_input_manifest),identical(f$gene,rep(core,3)))
  stopifnot(all(f$required_n==rep(c(47,16,16),each=5)),
     all(f$n==rep(c(378,113,113),each=5)),all(round(f$cpm_cutoff,2)==rep(c(24.31,55.16,71.74),each=5)),
     all(round(dsum$median_paired_delta,2)==c(0,-.04,-.14,-.11,.94)),
     all(round(tb$Fig1D_target_detection$pct_positive,1)==c(2.2,32.9,7.0,4.5,17.3)),
     all(tb$Fig1A_flow$nuclei==c(174420,152459,150372,66594,66102,12819,6848)),
     all(tb$Result2_3_expression_gates$inference=="NOT_TESTED"),
     all(tb$Result2_3_expression_gates$expression_eligible==rep(c(TRUE,TRUE,FALSE,FALSE),2)),
     all(vapply(core,function(g)sum(e$gene==g),integer(1))==56L))
  stopifnot(all(abs(b$pct-100*b$eligible/b$denominator)<1e-7),
            sum(b$eligible<0|b$eligible>b$denominator)==0,
            nrow(tb$Displayed_marker_bubbles)==288,nrow(tb$Marker_key)==24)
  for(nm in names(tb)) write.csv(tb[[nm]],file.path(td,paste0(nm,".csv")),row.names=FALSE,na="NA")
  # ---- Figure graphics. All dimensions use a common drawing grid. ----
  ramp <- function(cols) grDevices::colorRampPalette(cols,space="Lab")(101L)
  hm <- ramp(c("#F3F7FA","#B7DEE2","#50B0B6","#126986","#142F57"))
  dz <- ramp(c("#365BA1","#90B9D9","#F2F3F1","#F4AE70","#B52B33"))
  cool <- ramp(c("#F5F8FA","#CAE2EE","#68A4C1","#2E608D","#13355A"))
  sea <- ramp(c("#EEF6F5","#B3DCD0","#53A79D","#137977","#004C52"))
  U <- function(x) grid::unit(x,"native")
  points <- function(x) grid::unit(fac*x/72,"inches")
  tx <- function(x,y,s,sz=8.7,col=ink,face="plain",align="left",angle=0) {
    grid::grid.text(s,U(x),U(y),just=c(align,"centre"),rot=angle,
      gp=grid::gpar(fontfamily="sans",fontsize=sz*fac,fontface=face,col=col))
  }
  mid <- function(x,y,s,sz=8.7,col=ink,face="plain") tx(x,y,s,sz,col,face,"centre")
  rt <- function(x,y,s,sz=8.7,col=ink,face="plain") tx(x,y,s,sz,col,face,"right")
  line <- function(x,y,x1,y1,col=hair,lw=.8,lt=1)grid::grid.segments(U(x),U(y),U(x1),U(y1),
            gp=grid::gpar(col=col,lwd=lw*fac,lty=lt,lineend="round"))
  box <- function(x,y,w,h,fill,border=NA,lw=.5)grid::grid.rect(U(x),U(y),points(w),points(h),
            gp=grid::gpar(fill=fill,col=border,lwd=lw*fac))
  dot <- function(x,y,r,col,border=NA,lw=.55)grid::grid.circle(U(x),U(y),r=points(r),
            gp=grid::gpar(fill=col,col=border,lwd=lw*fac))
  perlab <- function(a) ifelse(is.na(a),"NA",ifelse(a>0 & a<.01,"<1",
       ifelse(a>.99 & a<1,">99",sprintf("%.0f",100*a))))
  # AD9 composite layout. Physical points and a fixed aspect ratio, shared with Figure 2.
  W <- 510; H <- 478; fac <- 1
  lower <- FALSE
  letter <- function(x) if(lower)tolower(x) else x
  ink <- "#132B3C"; subtle <- "#3F515D"; hair <- "#D2DEE3"
  title <- function(l,s,sub=NULL) {
    tx(0,4,letter(l),8,"#111920","bold");tx(11,4,s,7,ink,"bold")
    if(!is.null(sub)) tx(0,14,sub,6.08,subtle)
  }
  stripe <- function(x,y,colors,w,h=3.2)box(x+((0:100)+.5)*w/101,y,w/101+.16,h,colors)
  panel1A <- function(){
    title("A","Donor selection in the ROSMAP microglial atlas")
    rt(499,4,"Prefrontal cortex (PFC)",6.3,subtle)
    y <- c(18,32.1,46.2); flow <- tb$Fig1A_flow
    line(3,y[1],3,y[3],"#96B2C1",1.15)
    dot(3,y,c(2.1,2.1,2.55),c(gray,gray,teal))
    for(i in 1:3){
      tx(11,y[i]-3.2,c("Author-annotated microglia","Donor-linked microglia","PFC microglia")[i],6.32,if(i<3)ink else teal,"bold")
      tx(11,y[i]+3.55,c("Six brain regions","424 donors","423 donors")[i],5.78,subtle)
      rt(191,y[i],paste(fmt(flow$nuclei[i+1]),"nuclei"),6.7,if(i<3)ink else teal,"bold")
    }
    line(203,11,203,52,hair,.85)
    xx <- c(334,383,431,481)
    tx(215,14,"Donors",6.1,subtle,"bold");mid(xx,14,c(groups,"Total"),6.08,subtle,"bold")
    line(214,18,500,18,"#9BB1BE",.65)
    for(i in 1:4){
      y0 <- 22.7+8.65*(i-1)
      if(i==3)box(357,y0,286,8.55,"#FFF0E8")
      if(i==2)box(357,y0,286,8.55,"#E6F4F2")
      co <- c(ink,teal,orange,ink)[i]
      tx(215,y0,c("All PFC","All states, MIN20","MG0–MG2, MIN20","MG0–MG2, MIN50")[i],6.16,co,"bold")
      mid(xx[1:3],y0,pop[i,],6.25);mid(xx[4],y0,sum(pop[i,]),6.45,co,"bold")
    }
    tx(0,58.5,"2,087 nuclei lacked a donor ID.",5.85,subtle)
    rt(499,58.5,"MIN20 and MIN50 require ≥20 and ≥50 nuclei per donor, respectively, overall or in each paired state.",5.85,subtle)
  }
  # Only one scale factor for both directions. Keep the entire point layer including MG12.
  layer <- function(key,cx,y,h) {
    a <- maps[[key]]; k <- h/a$h; w <- k*a$w; x <- cx-w/2
    raster <- matrix(a$pal[as.integer(a$image)+1L],nrow=nrow(a$image))
    grid::grid.raster(grDevices::as.raster(raster),U(cx),U(y+h/2),
                     width=points(w),height=points(h),interpolate=(type!="pdf"))
    if(!is.null(a$anchor)){
      taken <- matrix(numeric(),ncol=2)
      for(id in rownames(a$anchor)){
        anchor <- a$anchor[id,]*k+c(x,y)
        xy0 <- expand.grid(dx=seq(-30,30,2),dy=seq(-24,24,2))
        xy0 <- xy0[order(xy0$dx^2+xy0$dy^2),]
        for(i in seq_len(nrow(xy0))){
          v <- anchor+as.numeric(xy0[i,])
          if(v[1]<11 || v[1]>234 || v[2]<y+4 || v[2]>y+h-3.7)next
          if(!nrow(taken)||all(abs(v[1]-taken[,1])>17 | abs(v[2]-taken[,2])>7.2))break
        }
        if(sum((anchor-v)^2)>49)line(anchor[1],anchor[2],v[1],v[2],ink,.7)
        ang <- seq(0,2*pi,length.out=12)
        mid(v[1]+.8*cos(ang),v[2]+.8*sin(ang),id,6.02,white,"bold")
        mid(v[1],v[2],id,6.02,ink,"bold")
        taken <- rbind(taken,v)
      }
    }
  }
  axes <- function(x,y){
    line(x,y,x+17,y,subtle,.83);line(x,y,x,y-17,subtle,.83)
    mid(x+9,y+4.5,"UMAP 1",5.55,subtle)
    tx(x-4.3,y-9,"UMAP 2",5.55,subtle,"plain","centre",90)
  }
  panel1B <- function(){
    title("B","Published microglial states (Sun et al.)","12 states including MG0 (homeostatic) and MG2 (inflammatory I)")
    layer("A",123,19,102);axes(11,42)
  }
  panel1C <- function(){
    title("C","PFC reclustering without panel genes",
       sprintf("13 Leiden clusters, adjusted Rand index versus %s = %.3f",letter("B"),ari))
    layer("B",122,19,102);axes(11,111)
  }
  xgene <- 85+91.3*(0:4)
  panel1D <- function(){
    title("D",paste("Nuclear detection on the UMAP in",letter("C")))
    dot(c(307,405),4,2.25,c("#D4DFE8",teal))
    tx(c(313,411),4,c("Undetected (0 counts)","Detected (≥1 count)"),6.1,subtle)
    tx(0,73,"Positive",6,subtle,"bold")
    for(j in 1:5){
      cx <- xgene[j]
      mid(cx,14,core[j],6.85,ink,"bold.italic")
      layer(core[j],cx,18.1,50.4)
      n <- tb$Fig1D_target_detection$n_positive[j]
      mid(cx,73,sprintf("%s  (%.1f%%)",fmt(n),100*n/66594),6.15,ink)
    }
  }
  panel1E <- function(){
    title("E","Expression filter across donor pseudobulks")
    dot(287,4,2.3,teal);tx(293,4,"Pass",6.1,teal,"bold")
    dot(324,4,2.1,white,"#92542D",1.2);tx(330,4,"Fail",6.1,"#804522","bold")
    tx(368,4,"Area",5.9,subtle);dot(c(395,431,466),4,4.15*sqrt(c(.1,.5,1)),gray)
    tx(c(399,437,473),4,c("10%","50%","100%"),5.85,subtle)
    tx(0,14,"Donors reaching the CPM cutoff. Rows are screened separately, requiring ≥47 donors overall or ≥16 per paired state.",6.05,subtle)
    tx(0,24,"MIN20 set",6,subtle,"bold")
    mid(xgene,24,core,6.68,ink,"bold.italic")
    line(0,28.3,500,28.3,"#A4BAC8",.7)
    for(i in 1:3){
      y <- 33.7+10.05*(i-1)
      row <- f[f$scope==scopes[i],]
      if(i==2)box(250,y,500,10,"#F1F6F8")
      tx(0,y,c("All states","MG0 paired","MG2 paired")[i],6.16,c(ink,blue,orange)[i],"bold")
      for(j in 1:5){
        co <- if(row$pass[j])teal else "#92542D"
        rad <- 4.15*sqrt(row$n_CPM_pass[j]/row$n[j])
        if(rad>0)dot(xgene[j]-14.7,y,rad,if(row$pass[j])co else white,co,if(row$pass[j])0.25 else 1)
        mid(xgene[j]+5,y,paste0(row$n_CPM_pass[j],"/",row$n[j]),6.43,co,"bold")
      }
    }
    line(0,58.9,500,58.9,hair,.55)
    tx(0,64.1,"Both paired rows include all diagnosis groups. Circle area shows the fraction reaching the cutoff. Zero has no circle.",5.85,subtle)
  }
  panel1F <- function(){
    title("F","Paired expression in 56 nonAD donors")
    dot(c(299,342),4,2.15,c(blue,orange));tx(c(305,348),4,c("MG0","MG2"),6.12,c(blue,orange),"bold")
    line(395,.2,395,7.8,ink,1.55);dot(395,4,2.1,white,ink,.97);tx(401,4,"Median and IQR",6.15,ink)
    tx(0,14,"Each line links one donor. Δ is the median within-donor difference (MG2 − MG0) in log₂ CPM.",6.05,subtle)
    ticks <- 3:10;ymap <- function(x)91-60*(x-3)/7
    stopifnot(min(e$MG0,e$MG2)>=3,max(e$MG0,e$MG2)<=10)
    tx(6,61,"TMM log₂ CPM",6.1,subtle,"plain","centre",90)
    rt(25,ymap(ticks),ticks,5.8,subtle)
    line(29,31,29,91,subtle,.62);line(27.5,ymap(ticks),29,ymap(ticks),subtle,.65)
    for(i in seq_along(core)){
      g <- core[i];q <- e[e$gene==g,];xc <- xgene[i]
      rt(xc-2.2,24,paste0(g,if(dsum$pass_both[i])"" else "†"),6.7,ink,"bold.italic")
      dd <- dsum$median_paired_delta[i]
      tx(xc+2,24,paste0("Δ ",if(dd>0)"+" else "",sub("-","−",sprintf("%.2f",dd))),6.1,subtle,"bold")
      line(xc-36,91,xc+36,91,hair,.7)
      off <- 3.65*(2*((seq_len(nrow(q))*.618033989)%%1)-1)
      xp <- xc+c(-19,19)
      line(xp[1]+off,ymap(q$MG0),xp[2]+off,ymap(q$MG2),"#465E7A55",.53)
      for(j in 1:2) {
        nm <- c("MG0","MG2")[j];v <- q[[nm]];co <- c(blue,orange)[j]
        pos <- q[[paste0("counts_",nm)]]
        dot(xp[j]+off,ymap(v),.99,ifelse(pos,paste0(co,"87"),white),paste0(co,"C0"),.36)
        qs <- quantile(v,c(.25,.5,.75)); x0 <- xp[j]+c(-8.1,8.1)[j]
        line(x0,ymap(qs[1]),x0,ymap(qs[3]),ink,1.86);dot(x0,ymap(qs[2]),1.83,white,ink,.94)
        mid(xp[j],98,nm,6.07,co,"bold")
      }
    }
    tx(0,108,"† Failed the filter in at least one state across 113 pairs. Open colored points indicate zero counts. No hypothesis tests were performed.",5.87,subtle)
  }
  ys <- 35.8+7.01*(0:11)
  panelS1A <- function(){
    title("A","Donor representation by state")
    tx(0,14,"Donors with ≥20 nuclei",6,subtle)
    tx(89,14,"Group share",5.88,subtle)
    stripe(152,11.5,cool,80,3.2)
    mid(c(152,192,232),18,c("0%","35%","70%"),5.56,subtle)
    gx <- 139+42*(0:2)
    tx(0,25,"Microglial state",6.1,subtle,"bold")
    mid(gx,23.6,groups,6.06,ink,"bold");mid(gx,29.1,paste0("n = ",den),5.35,subtle)
    for(i in seq_along(sc)){
      n <- getN(sc[i],grp=groups);fraction <- n/den
      y <- ys[i]
      co <- if(sc[i]%in%c("MG0","MG2"))pals[i] else ink
      tx(0,y,sc[i],6,co,"bold");tx(24,y,ref$annotation[i],5.99,co)
      box(gx,y,41,6.67,cool[1+round(100*pmin(fraction/.7,1))])
      mid(gx,y,n,5.97,ifelse(fraction>.39,white,ink),"bold")
    }
  }
  panelS1B <- function(){
    title("B","Donors paired with MG0","Each state must meet the threshold in the same donor.")
    col50 <- "#875187"
    dot(2,24,2.1,teal);tx(7,24,"MIN20",6.05,teal,"bold")
    dot(46,24,1.94,white,col50,1.16);tx(51,24,"MIN50",6.05,col50,"bold")
    rt(241,24,"Paired donors",6,subtle)
    xmap <- function(n)31+n/220*138
    yy <- ys[-1]
    box(121,yy[2],242,7,"#FFF0E8")
    ticks <- seq(0,200,50)
    line(xmap(0),37,xmap(220),37,subtle,.62)
    line(xmap(ticks),35.6,xmap(ticks),37,subtle,.6)
    mid(xmap(ticks),32,ticks,5.7,subtle)
    mid(c(191,227),32,c("MIN20","MIN50"),5.99,c(teal,col50),"bold")
    for(i in 1:11){
      a <- getN(sc[i+1],20,TRUE);b0 <- getN(sc[i+1],50,TRUE)
      y <- yy[i];x1 <- xmap(a);x0 <- xmap(b0)
      tx(0,y,sc[i+1],6,if(i==2)orange else ink,"bold")
      dy <- if(x1-x0<4)1.48 else 0
      line(x0,y+dy,x1,y-dy,"#9BB0BD",1.47)
      dot(x1,y-dy,1.84,teal);dot(x0,y+dy,1.58,white,col50,1.02)
      mid(c(191,227),y,c(a,b0),6.18,c(teal,col50),"bold")
    }
  }
  panelS1C <- function(){
    title("C","Distribution of published states across clusters",
            sprintf("Each row sums to 100%% before rounding. Adjusted Rand index = %.3f.",ari))
    step <- 252/length(cc);xx <- 26+step*(seq_along(cc)-.5)
    yy <- 31.4+6.28*(0:11)
    box(xx,19.2,step-1,2,palc);mid(xx,24.6,cc,5.67,ink,"bold")
    for(i in seq_along(sc)){
      box(1.4,yy[i],2.5,5.7,pals[i]);tx(5.3,yy[i],sc[i],5.66,ink,"bold")
      v <- freq[i,]
      box(xx,yy[i],step-.66,5.92,hm[1+round(100*v)])
      show <- which(v>=.05)
      if(length(show))mid(xx[show],yy[i],sprintf("%.0f",100*v[show]),5.62,ifelse(v[show]>.48,white,ink),"bold")
    }
    tx(0,110.3,"Labels omitted below 5%",5.76,subtle)
    tx(123,110.3,"Row share",5.76,subtle)
    stripe(168,108,hm,87)
    mid(c(168,211.5,255),114,c("0%","50%","100%"),5.41,subtle)
  }
  panelS1D <- function(){
    title("D","Principal components and library size",
          sprintf("PCs 1–30 explain %.2f%% of standardized variance.",qc$cumulative_pct[30]))
    xx <- function(i)19+(i-1)*3.73
    ticks <- c(1,10,20,30,40,50);xm <- xx(1:50)
    yy <- function(v)53.3-25*v
    tx(0,23,"Variance per PC (%)",6.04,ink,"bold")
    axis_pca <- function(y,tick,lab,base){
      line(16,y[1],16,tail(y,1),subtle,.59);line(14.6,y,16,y,subtle,.6)
      rt(12,y,lab,5.5,subtle)
      line(16,base,204,base,subtle,.59);line(xx(tick),base,xx(tick),base+1.4,subtle,.59)
      mid(xx(tick),base+5.4,tick,5.53,subtle)
    }
    h <- qc$variance_pct
    box(xm,(yy(h)+53.3)/2,2.8,53.3-yy(h),ifelse(1:50<=30,teal,"#A4B9C6"))
    line(xx(30.5),27,xx(30.5),54,subtle,.72,"33")
    axis_pca(yy(c(0,.5,1)),ticks,c("0.0","0.5","1.0"),53.3)
    tx(0,67,"Spearman correlation with total counts",6.03,ink,"bold")
    h <- qc$spearman_depth
    tx(0,74.7,sprintf("PC1   ρ = %.3f       PC2   ρ = %.3f",h[1],h[2]),5.89,subtle)
    yy <- function(v)90.5-11.1*v
    box(xm,(yy(h)+90.5)/2,2.8,abs(90.5-yy(h)),ifelse(h<0,blue,orange))
    line(16,90.5,204,90.5,subtle,.6)
    line(xx(30.5),79,xx(30.5),101.6,subtle,.72,"33")
    axis_pca(yy(c(-1,0,1)),ticks,c("−1","0","1"),101.6)
    mid(110,114,"Principal component",5.8,subtle)
  }
  panelS1E <- function(){
    title("E","Published markers across microglial states")
    tx(0,14,"Two non-panel genes per state in source order",5.82,subtle)
    tx(251,4,"Detected",5.95,subtle)
    dot(c(286,316,346),4,2.98*sqrt(c(.1,.5,.9)),"#527394")
    tx(c(290,321,351),4,c("10%","50%","90%"),5.72,subtle)
    tx(381,4,"Mean z",5.94,subtle)
    stripe(413,4,dz,79);mid(c(413,452.5,492),10.2,c("−2","0","2"),5.54,subtle)
    xx <- 131+(0:23)*15.5; yy <- 38.2+(0:11)*6.44
    mk <- tb$Marker_key$gene;mb <- tb$Displayed_marker_bubbles
    for(j in seq_along(sc)){
      u <- c(2*j-1,2*j)
      box(mean(xx[u]),33,29.9,1.95,pals[j])
      for(k in u)tx(xx[k]-3.8,30.2,mk[k],5.65,ink,"italic","left",41)
      if(j%%2==0)box(250,yy[j],500,6.36,"#F3F7F9")
    }
    tx(0,32.2,"State",5.85,subtle,"bold");rt(119,32.2,"Nuclei",5.85,subtle,"bold")
    for(j in seq_along(sc)){
      box(1.3,yy[j],2.5,5.8,pals[j]);tx(5,yy[j],sc[j],5.75,ink,"bold")
      tx(25,yy[j],ref$annotation[j],5.65,ink);rt(119,yy[j],fmt(ref$nuclei[j]),5.68,subtle)
      temp <- mb[mb$state==sc[j],];temp <- temp[match(mk,temp$gene),]
      stopifnot(identical(temp$gene,mk),all(is.finite(temp$z)))
      colors <- dz[1+round((pmax(-2,pmin(2,temp$z))+2)*25)]
      rr <- sqrt(temp$pct_detected/100)*2.98
      dot(xx,yy[j],rr,colors,"#718398",.31)
    }
    line(123,35,123,yy[12]+3,hair,.6)
    for(j in seq(2,22,2))line(xx[j]+7.75,35,xx[j]+7.75,yy[12]+3,hair,.51)
  }
  panelS1F <- function(){
    title("F","Detection across the 50-gene panel")
    tx(279,4,"Detected",5.95,subtle);stripe(315,3.4,sea,81)
    mid(c(315,355.5,396),9.6,c("0%","50%","100%"),5.45,subtle)
    box(421,4,7,6.5,"#DFE3E8");tx(428,4,"NA   Feature absent",5.83,subtle)
    bands <- list(c(8,9,8),c(11,14))
    labs <- list(c("NAD⁺ biosynthesis","Kynurenine pathway and QPRT","NAD⁺ consumption"),
                 c("Redox regulation","Microglial function and lysosomes"))
    cols <- list(c("#2F629E","#027C76","#815688"),c("#82601F","#4B6479"))
    step <- 17.6;xx <- 60.8+step*(0:24)
    for(j in 1:2){
      k <- (1:25)+25*(j-1);top <- 16+50*(j-1); y <- top+32
      lim <- c(0,cumsum(bands[[j]]))
      for(i in seq_along(labs[[j]])){
        x1 <- xx[lim[i]+1]-step/2+.8;x2 <- xx[lim[i+1]]+step/2-.8
        mid((x1+x2)/2,top,labs[[j]][i],6.06,cols[[j]][i],"bold")
        line(x1,top+3.9,x2,top+3.9,cols[[j]][i],1.07)
      }
      for(i in seq_along(xx)){
        gene <- pd$gene[k[i]]
        tx(xx[i]-3.45,y-5.6,gene,5.87,if(gene%in%core)teal else ink,
           if(gene%in%core)"bold.italic" else "italic","left",44)
      }
      for(i in 1:2){
        y1 <- y+(i-1)*8
        tx(0,y1,c("Nuclei","Donors")[i],5.89,ink,"bold")
        rt(49,y1,c("66,594","378")[i],5.65,subtle)
        v <- if(i==1)pd$nuclear_fraction[k] else pd$donor_fraction[k]
        col <- sea[1+round(100*v)];col[is.na(v)]<-"#DFE3E8"
        box(xx,y1,17,7.6,col)
        mid(xx,y1,perlab(v),5.86,ifelse(!is.na(v)&v>.6,white,ink),"bold")
      }
    }
  }
  push <- function(x,y,w,h)grid::pushViewport(grid::viewport(x=points(x),y=grid::unit(1,"npc")-points(y),
         width=points(w),height=points(h),just=c("left","top"),xscale=c(0,w),yscale=c(h,0)))
  place <- function(fn,x,y,w,h){push(x,y,w,h);fn();grid::popViewport()}
  fun <- list(panel1A,panel1B,panel1C,panel1D,panel1E,panel1F,
              panelS1A,panelS1B,panelS1C,panelS1D,panelS1E,panelS1F)
  slots <- rbind(c(5,4,500,63),c(5,71,244,122),c(263,71,242,122),c(5,207,500,77),
                 c(5,290,500,68),c(5,365,500,112),
                 c(5,4,244,117),c(263,4,242,117),c(5,126,279,118),c(300,126,205,118),
                 c(5,249,500,113),c(5,366,500,111))
  compose <- function(k){
    for(j in if(k==1) 1:6 else 7:12)
      place(fun[[j]],slots[j,1],slots[j,2],slots[j,3],slots[j,4])
    if(k==1)mid(255,197.5,paste0(letter("B")," and ",letter("C"),
       " show separate UMAPs of the same 66,594 nuclei. Donor comparisons use the published states in ",letter("B"),"."),5.95,subtle)
    yy <- if(k==1)c(67,203,286,360) else c(123,246,363)
    line(5,yy,505,yy,"#B6C8CD",.68)
  }
  export <- function(nm,fn,w,h,type="pdf") {
    path <- file.path(out,paste0(nm,switch(type,pdf=".pdf",png="_300dpi.png",tiff="_600dpi.tiff")))
    wi <- fac*w/72; hi <- fac*h/72
    if(type=="pdf") {
      grDevices::cairo_pdf(path,width=wi,height=hi,bg=white,family="sans",fallback_resolution=600)
    } else if(type=="png") {
      grDevices::png(path,width=wi,height=hi,units="in",res=300,type="cairo",bg=white)
    } else {
      grDevices::tiff(path,width=wi,height=hi,units="in",res=600,type="cairo",bg=white,compression="lzw")
    }
    on.exit(grDevices::dev.off())
    grid::grid.newpage();push(0,0,w,h);fn();grid::popViewport()
  }
  dir.create(file.path(out,"Panels"))
  dir.create(file.path(out,"Lowercase"))
  ids <- c(paste0("Figure1",LETTERS[1:6]),paste0("FigureS1",LETTERS[1:6]))
  for(type in c("pdf","png","tiff")){
    message("Exporting ",type," composites and panels")
    for(low in c(FALSE,TRUE)){
      lower <- low
      nm <- if(low)"Lowercase/" else ""
      export(paste0(nm,"Figure1",if(low)"a-f" else "A-F","_v3.4"),function()compose(1),W,H,type)
      export(paste0(nm,"FigureS1",if(low)"a-f" else "A-F","_v3.4"),function()compose(2),W,H,type)
    }
    lower <- FALSE
    for(i in seq_along(fun)){
      wi <- slots[i,3];hi <- slots[i,4]
      export(paste0("Panels/",ids[i],"_v3.4"),function()place(fun[[i]],5,4,wi,hi),wi+10,hi+8,type)
    }
  }
  src <- c("Fig1A_flow, Fig1A_populations","Reference_states",
           "Leiden_resolution_check, State_by_cluster, Panel_exclusion","Fig1D_target_detection",
           "Fig1E_expression_eligibility, Panel50_filterByExpr, Branch_eligibility",
           "Fig1F_paired_summary, Fig1F_paired_differences",
           "FigS1AB_donor_coverage","FigS1AB_donor_coverage","State_by_cluster",
           "PCA_diagnostics","Displayed_marker_bubbles, Marker_key","FigS1F_detection, FigS1F_display_key")
  map <- data.frame(panel=ids,source_tables=src,denominators=c(
      "Six regions, then PFC donor groups","66594 PFC nuclei","66594 PFC nuclei",
      "66594 PFC nuclei","378 donors overall, 113 donors in each paired state",
      "56 nonAD pairs, filter flags based on all 113 pairs","218, 132, 73 PFC donors",
      "423 PFC donors","Nuclei per published state","66594 PFC nuclei",
      "Nuclei per published state","66594 nuclei, 378 all-state donor pseudobulks"))
  write.csv(map,file.path(out,"Panel_index.csv"),row.names=FALSE)
  files <- list.files(out,pattern="[.](pdf|png|tiff)$",recursive=TRUE,full.names=TRUE)
  stopifnot(length(files)==48,all(file.size(files)>0),length(list.files(td))==22)
  writeLines(c("AD9 Result 1 v3.4",source_mode,paste("Donor analysis run",x$runs[1]),
    paste("PFC clustering run",x$runs[2]),"Figures 1A-F and S1A-F. No refitting, no disease tests.",
    "Checks passed for 7 input hashes, 192 coverage rows, 156 state/cluster cells,",
    "5 gene detection totals, 15 filter entries and 56 nonAD pairs for each displayed gene.",
    "UMAP layers were generated from fixed fits. No donor or cell identifiers in the bundled input.",
    capture.output(sessionInfo())),file.path(out,"Run_info.txt"))
  message("Result 1 v3.4 complete. Output: ",out)
  invisible(out)
  }
  render_result1()
})
