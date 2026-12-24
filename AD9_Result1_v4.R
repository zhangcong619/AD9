# AD9  |  R source only  |  R01
# Local input directory: AD9_Result1_v4/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Result1_v4.zip
# Archive SHA-256: 5615be0e6ddbbedaa7db0bad0b820ee4994e8206f5239ee7324210cae5b251c8
# Original R SHA-256: c88aa29c85b8f234fe0360378a902282cb37bdb28e55c8f538f7ef49abca356d
# Input files are external. Retain the complete, unmodified Inputs directory.
# ==============================================================================
# AD9  |  Result 1  |  Figure 1 and Supplementary Figure S1
# Stage 4.9 results. Frozen descriptive data. Rebuild, validate and export.
# Windows: save this script under E:/AD9/ and run in RStudio:
# source("E:/AD9/AD9_Result1_v4.R", encoding = "UTF-8")
# The two UMAP images are original archived renderings. No coordinates simulated.
# See AD9_Result1_v4/Audit/Source_manifest.csv for exact provenance.
# ==============================================================================
local({
  main <- function() {
    suppressPackageStartupMessages(library(grid))
    # AD9_ROOT is optional for portable execution. The requested default is E:/AD9/.
    root <- Sys.getenv("AD9_ROOT", unset = "E:/AD9/")
    if (!dir.exists(root)) stop("Missing root directory: ", root)
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    wd0 <- setwd(root)
    on.exit(setwd(wd0), add = TRUE)
    opt0 <- options(OutDec = ".", stringsAsFactors = FALSE, warn = 1)
    on.exit(options(opt0), add = TRUE)
    project <- file.path(root, "AD9_Result1_v4")
    input <- file.path(project, "Inputs")
  local_index <- file.path(input, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="201d5cddd58685f9081acd31637b8032")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)
    if (!all(capabilities(c("cairo", "png", "tiff"))))
      stop("An R build with Cairo, PNG and TIFF support is required.")
    read_in <- function(filename)
      utils::read.csv(file.path(input, filename), fileEncoding = "UTF-8-BOM",
                      check.names = FALSE, na.strings = c("NA",""), stringsAsFactors = FALSE)
    index <- read_in("MD5.csv")
    stopifnot(nrow(index) == 23L, !anyDuplicated(index$file),
              !any(grepl("[/\\\\]", index$file)), all(file.exists(file.path(input,index$file))))
    md <- unname(tools::md5sum(file.path(input, index$file)))
    if (!identical(md, index$md5))
      stop("Input differs from archive: ", paste(index$file[md != index$md5], collapse = ", "))
    base <- file.path(project, "Rebuild", format(Sys.time(), "%Y%m%d_%H%M%S"))
    out <- base
    k <- 0L
    while (dir.exists(out)) { k <- k + 1L; out <- paste0(base, "_", k) }
    dir.create(file.path(out, "Figures"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(out, "Audit"), showWarnings = FALSE)
    if (!dir.exists(file.path(out, "Audit"))) stop("Output directory cannot be created.")
    write_audit <- function(x,nm) {
      utils::write.csv(x,file.path(out,"Audit",nm),row.names=FALSE,na="",fileEncoding="UTF-8")
    }
    # 1. Read frozen aggregates, with separate identifiers for scopes and gene sets.
    flow <- read_in("Fig1A_flow.csv")
    pop <- read_in("Fig1A_populations.csv")
    groups <- read_in("03_Donor_flow.csv")
    nucleus <- read_in("Fig1D_target_detection.csv")
    expr <- read_in("Fig1E_expression_eligibility.csv")
    states <- read_in("Reference_states.csv")
    mix <- read_in("State_by_cluster.csv")
    lei <- read_in("Leiden_resolution_check.csv")
    regional <- subset(read_in("03_Matrix_QC.csv"), definition == "Main")
    graph <- read_in("15_Biochemical_graph.csv")
    network <- read_in("Table_S5_Network_membership.csv")
    primary <- read_in("Table_S7_Primary_contrasts.csv")
    count50 <- read_in("Table_S22_Expression_coverage.csv")
    members <- read_in("Table_S23_Biochemical_map.csv")
    selection <- read_in("Table_S35_Paired_eligibility.csv")
    donor_tab <- read_in("Table_S37_Donors.csv")
    genes <- c("KMO", "KYNU", "HAAO", "QPRT", "NAMPT")
    scopes <- c("All", "Paired_MG0", "Paired_MG2")
    dx <- c("nonAD","earlyAD","lateAD")
    studies <- c("GSE148822","GSE160936","GSE99074")
    blocks <- paste0("B",1:7)
    as_bool <- function(v) {
      x <- as.logical(v); if (anyNA(x)) stop("Missing or nonlogical entry.")
      x
    }
    checks <- data.frame(item=character(),status=character(),detail=character())
    verify <- function(item, value, detail="") {
      if (!length(value) || !isTRUE(all(value)))
        stop("Frozen-data audit failed: ",item," (",detail,")")
      checks <<- rbind(checks,data.frame(item=item,status="PASS",detail=detail))
    }
    verify("Input integrity", md==index$md5, "23 input files")
    verify("ROSMAP order", identical(groups$group,dx) &&
      identical(pop$population, c("PFC","All_MIN20","Paired_MIN20","Paired_MIN50")))
    pop_matrix <- as.matrix(pop[dx])
    verify("Fig 1f group counts",pop_matrix == t(as.matrix(groups[c("PFC","All20","Pair20","Pair50")])))
    verify("Table S37 group counts", pop_matrix==matrix(as.integer(as.matrix(donor_tab[c(1,2,7,8),dx])),4,3))
    verify("Nested denominators", rowSums(pop_matrix)==pop$total & pop$total==c(423,378,113,18))
    verify("Nested groups",apply(pop_matrix,2,diff)<=0)
    verify("PFC nuclei",flow$nuclei[4:6]==c(66594,66102,12819))
    verify("PFC donors",flow$donors[4:6]==pop$total[1:3])
    verify("Reference states",sum(states$nuclei)==flow$nuclei[4] &&
             nrow(states)==12 && !("MG9" %in% states$state))
    verify("Paired proportion",round(100*pop$total[3]/pop$total[2],1)==29.9,"113 of 378")
    sel <- subset(selection, stratum=="All")
    sn <- sel[sel$variable=="nuclei",]
    sx <- sel[sel$variable=="male",]
    verify("Table S35 donor selection", sn$n_in==113 && sn$n_out==265 &&
      all(round(c(sn$mean_in,sn$mean_out))==c(263,137)) &&
      all(round(100*c(sx$mean_in,sx$mean_out),1)==c(40.7,53.2)))
    # 2. Reconcile the five plotted transcripts with S22. A nonzero count
    #    is distinct from the depth-adjusted CPM filter and gene eligibility.
    nucleus <- nucleus[match(genes,nucleus$gene),]
    verify("Nuclear detection",nucleus$n_total==flow$nuclei[4] &
           abs(100*nucleus$n_positive/nucleus$n_total-nucleus$pct_positive)<1e-8)
    key <- function(x) paste(x$scope,x$gene,sep="|")
    ordering <- paste(rep(scopes,each=length(genes)),rep(genes,3),sep="|")
    ex20 <- subset(count50, min_nuclei==20)
    verify("Matching expression rows",!anyDuplicated(key(ex20)) &&
           !anyDuplicated(key(expr)) && setequal(key(expr), ordering))
    expr <- expr[match(ordering,key(expr)),]
    sub20 <- ex20[match(ordering,key(ex20)),]
    for (nm in c("n","total_count","detected","n_CPM_pass","cpm_cutoff","required_n","pass"))
      verify(paste("S22",nm),isTRUE(all.equal(expr[[nm]],sub20[[nm]],check.attributes=FALSE)))
    verify("Library counts",expr$n==rep(c(378,113,113),each=5))
    smallest <- apply(pop_matrix[c(2,3,3),],1,min)
    minimum <- ceiling(ifelse(smallest<=10,smallest,10+0.7*(smallest-10)))
    verify("Minimum libraries",expr$required_n==rep(minimum,each=5))
    cuts <- expr$cpm_cutoff[c(1,6,11)]
    verify("CPM thresholds",round(cuts,2)==c(24.31,55.16,71.74))
    verify("Single cutoff per scope",expr$cpm_cutoff==rep(cuts,each=5))
    verify("CPM pass implies detection",expr$n_CPM_pass<=expr$detected & expr$detected<=expr$n)
    verify("Pass rule",expr$pass==(expr$total_count>=15 & expr$n_CPM_pass>=expr$required_n))
    mat <- function(nm) matrix(expr[[nm]],5,3,dimnames=list(genes,scopes))
    passed <- mat("pass"); at_cut <- mat("n_CPM_pass"); observed <- mat("detected")
    paired <- passed[,2]&passed[,3]
    verify("Overall gene set", identical(genes[passed[,1]],genes[-1]))
    verify("Paired gene set", identical(genes[paired],c("KYNU","NAMPT")))
    verify("QPRT counts",observed["QPRT",]==c(352,98,94) & at_cut["QPRT",]==c(95,0,0))
    verify("HAAO above CPM",at_cut["HAAO",]==c(240,7,2))
    verify("KMO above CPM",at_cut["KMO",]==c(32,1,0))
    verify("M3 and M4 do not qualify for pairing",sum(paired[1:3])<2 && !paired["QPRT"])
    verify("I34 and I14",setequal(primary$term[primary$status=="NOT_ESTIMABLE"],c("I34","I14")))
    # 3. Coverage by network branch and external series. No significance testing.
    network <- network[order(match(network$block,blocks),seq_len(nrow(network))),]
    presence <- do.call(cbind,lapply(network[studies],as_bool))
    rownames(presence) <- network$gene
    shared <- rowSums(presence)==3
    verify("Expanded network",nrow(network)==49 && !anyDuplicated(network$gene) &&
             all(network$block %in% blocks))
    verify("GEO totals",colSums(presence)==c(46,42,35))
    verify("Shared genes",all(shared==as_bool(network$common)) && sum(shared)==34)
    coverage <- cbind(presence,Common=shared)
    counts <- rowsum(coverage*1L,network$block)[blocks,,drop=FALSE]
    totals <- as.numeric(table(factor(network$block,levels=blocks)))
    verify("Branch denominators",totals==c(4,4,4,6,5,13,13))
    verify("Common by branch",counts[,"Common"]==c(1,2,2,5,2,11,11))
    verify("Reaction membership",all(members$reaction %in% graph$id) &&
           all(graph$from[match(members$reaction,graph$id)]==members$from) &&
           all(graph$to[match(members$reaction,graph$id)]==members$to))
    verify("Cross-tabulation",sum(mix$n)==flow$nuclei[4] &&
           length(unique(mix$cluster))==lei$communities[lei$primary] &&
           all(tapply(mix$n,mix$state,sum)[states$state]==states$nuclei))
    verify("Leiden settings",lei$resolution==c(.5,1,1.5) &
           lei$communities==c(10,13,23) & round(lei$ARI_to_MG,3)==c(.386,.289,.208))
    verify("External nuclei",regional$accession==studies[1:2] &
             regional$all_nuclei==c(159216,21195) & regional$model_nuclei==c(139705,21195) &
             regional$n_AD+regional$n_control==c(15,12))
    # 4. Load exact raster layers from the earlier rendered UMAPs. The archived
    # PDF labels are separate. The two maps have unrelated coordinate systems.
    load_map <- function(letter) {
      p <- paste0("Panel",letter)
      con <- gzfile(file.path(input,paste0(p,"_rgba.gz")),"rb")
      on.exit(close(con), add=TRUE)
      sz <- readBin(con,"integer",2L,size=4L,endian="little")
      stopifnot(identical(sz,c(2069L,1170L)))
      pix <- readBin(con,"integer",prod(sz),size=4L,endian="little")
      stopifnot(length(pix)==prod(sz))
      dim(pix) <- rev(sz)
      class(pix) <- "nativeRaster"
      attr(pix,"channels") <- 4L
      list(img=pix,ratio=sz[1]/sz[2],labels=read_in(paste0(p,"_labels.csv")))
    }
    original <- load_map("B"); alternate <- load_map("C")
    verify("UMAP label sets",setequal(states$state,original$labels$label) &&
      setequal(mix$cluster,alternate$labels$label))
    verify("UMAP anchor integrity",all(vapply(list(original,alternate),function(m){
      z <- as.matrix(m$labels[c("x_fraction","y_fraction")])
      all(is.finite(z) & z>=0 & z<=1) && !anyDuplicated(m$labels$label)
    },logical(1))))
    write_audit(original$labels,"Figure1c_archived_labels.csv")
    write_audit(alternate$labels,"Figure1e_archived_labels.csv")
    write_audit(pop,"Figure1f_donors.csv")
    write_audit(expr,"Figure1g_libraries.csv")
    write_audit(data.frame(branch=blocks,n=totals,counts),"Figure1b_branch_counts.csv")
    write_audit(data.frame(block=network$block,gene=network$gene,coverage,row.names=NULL),
                "Figure1b_genes_clockwise.csv")
    write_audit(nucleus,"Figure1g_nuclear_detection.csv")
    write_audit(lei,"FigureS1c_clustering.csv")
    write_audit(regional,"FigureS1d_external.csv")


    # 5. Graphic primitives. Coordinates are in 1/72-inch units from top left.
    #    All plates have the same width. UMAPs and the correspondence diagram share the middle row.
    width_mm <- 180; height_mm <- 170
    # Both figures use the same 18:17 width:height ratio. Target size is in mm.
    W <- width_mm*72/25.4; H <- 478  # H is used only by the reading companion
    main_h <- supp_h <- height_mm*72/25.4
    verify("Print aspect ratio",abs(W/main_h - 18/17) < 1e-10 && main_h==supp_h)
    verify("Original UMAP resolution at placed size",min(1170*72/c(105,106)) >= 600)
    # Uniform size factor for pathway and radial atlas. Distances and radii
    # scale together. Main labels use at least 6 points in the drawing.
    sc <- 1
    ink <- "#142F47"; grey <- "#3C566C"; line <- "#CEDAE0"; faint <- "#EFF4F6"
    teal <- "#007769"; dark <- "#006B60"; light <- "#DFF2EE"
    rust <- "#B63F23"; blue <- "#305F9A"; violet <- "#754E88"; white <- "#FFFFFF"
    colours <- c(blue,teal,violet)
    face <- Sys.getenv("AD9_FONT",unset="Arial")
    ux <- function(z) unit(z*sc,"bigpts")
    uy <- function(z) unit(1,"npc") - ux(z)
    txt <- function(x,y,s,size=8.6,col=ink,bold=FALSE,just="centre",italic=FALSE,rot=0) {
      ft <- if (bold && italic) "bold.italic" else if (bold) "bold" else if (italic) "italic" else "plain"
      grid.text(as.character(s),ux(x),uy(y),hjust=switch(just,left=0,right=1,centre=.5),
                vjust=.5,rot=rot,gp=gpar(fontfamily=face,fontface=ft,fontsize=max(6,sc*size),col=col,lineheight=1.06))
    }
    rect <- function(x,y,w,h,fill,edge=NA,lwd=.65,r=0) {
      gp <- gpar(fill=fill,col=edge,lwd=lwd)
      if(r>0) grid.roundrect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),r=ux(r),gp=gp)
      else grid.rect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),gp=gp)
    }
    dot <- function(x,y,r,fill,edge=NA,lwd=.8)
      grid.circle(ux(x),uy(y),r=ux(r),gp=gpar(fill=fill,col=edge,lwd=lwd))
    seg <- function(x1,y1,x2,y2,col=line,lwd=.85,dash=1)
      grid.segments(ux(x1),uy(y1),ux(x2),uy(y2),gp=gpar(col=col,lwd=lwd,lty=dash,lineend="butt"))
    path <- function(x,y,col=grey,lwd=1.25,tip=FALSE)
      grid.lines(ux(x),uy(y),arrow=if (tip) arrow(length=ux(3.7),type="closed",angle=24) else NULL,
                 gp=gpar(col=col,fill=col,lwd=lwd,lineend="butt",linejoin="round"))
    headp <- function(x,y,let,title) {
      txt(x,y-.3,let,10.9,teal,TRUE,"left")
      txt(x+11.3,y,title,8.7,ink,TRUE,"left")
    }
    commas <- function(z) format(z,big.mark=",",trim=TRUE,scientific=FALSE)
    new_page <- function() {
      grid.newpage()
      grid.rect(gp=gpar(fill=white,col=NA))
    }
    # 6. Figure 1a. Selected reaction routes. Edge widths carry no flux units.
    #    The layout is designed for this panel. Link identities use the graph.
    map_edges <- c("R01","R02","R05","R07","R08","R09","R12","R14","R15",
                   "R16","R19","R03","R06","R10","R13","R17","R26","R21","R22","R23")
    shown <- graph[match(map_edges,graph$id),]
    verify("Biochemical links", paste(shown$from,shown$to)==c(
      "Trp NFK","NFK Kyn","Kyn 3HK","3HK 3HAA","3HAA ACMS","ACMS QA",
      "QA NaMN","NaMN NAAD","NAAD NAD","NAM NMN","NMN NAD",
      "Kyn KYNA","3HK XA","ACMS AMS","NAc NaMN","NR NMN","NAD NADP",
      "NAD NAM","NAD NAM","NAD NAM"))
    write_audit(shown,"Figure1a_reaction_key.csv")


    # 7. Display-only transformations of the archived counts.
    # The UpSet denominator is 378 (>=20 total), not 423 PFC donors.
    cv <- read_in("FigS1AB_donor_coverage.csv")
    pulled <- function(thresh, state_id, paired_with_id="None", group_vec=dx) {
      z <- cv[cv$min_nuclei==thresh & cv$state==state_id &
              cv$paired_with==paired_with_id,]
      stopifnot(!anyDuplicated(z$group), all(group_vec %in% z$group))
      as.integer(z$eligible[match(group_vec,z$group)])
    }
    verify("State coverage denominators",cv$denominator==c(218,132,73,423)[match(cv$group,c(dx,"All"))])
    verify("All states combined",pulled(20,"All")==pop_matrix[2,])
    both <- pulled(20,"MG2","MG0")
    verify("Published paired donors",both==pop_matrix[3,] & pulled(50,"MG2","MG0")==pop_matrix[4,])
    only0 <- pulled(20,"MG0")-both
    only2 <- pulled(20,"MG2")-both
    neither <- pop_matrix[2,]-only0-only2-both
    sets <- cbind(Both=both,MG0_only=only0,MG2_only=only2,Neither=neither)
    rownames(sets) <- dx
    verify("Disjoint eligibility",all(sets>=0) && all(rowSums(sets)==pop_matrix[2,]) &&
      all(colSums(sets)==c(113,138,61,66)) && sum(sets)==378)
    verify("MG0 and MG2 margins",sum(both+only0)==251 && sum(both+only2)==174)
    write_audit(data.frame(group=c(dx,"Total"),rbind(sets,colSums(sets)),row.names=NULL),
                "Figure1f_disjoint_intersections.csv")
    ns <- length(states$state)
    by20 <- t(vapply(states$state,function(id) pulled(20,id),integer(3)))
    by50 <- t(vapply(states$state,function(id) pulled(50,id),integer(3)))
    colnames(by20) <- colnames(by50) <- dx
    verify("State thresholds",by50<=by20 & by20>=0)
    verify("State totals",rowSums(by20)==vapply(states$state,
       function(id) pulled(20,id,group_vec="All"),integer(1)))
    verify("Strict totals",rowSums(by50)==vapply(states$state,
       function(id) pulled(50,id,group_vec="All"),integer(1)))
    verify("State sum to all nuclei",sum(states$nuclei)==66594)
    pc20 <- sweep(by20,2,pop_matrix[1,],"/")*100
    write_audit(data.frame(state=states$state,annotation=states$annotation,nuclei=states$nuclei,
       by20,all20=rowSums(by20),all50=rowSums(by50),row.names=NULL),
       "FigureS1b_state_coverage.csv")
    C <- sprintf("C%02d",1:13)
    M <- xtabs(n ~ state + cluster,mix)[states$state,C]
    verify("All 155 nonempty ribbon counts",sum(M>0)==155 && sum(M)==66594)
    verify("All state-cluster cells",nrow(mix)==156 && all(rowSums(M)==states$nuclei) &&
       min(colSums(M))==lei$n_smallest[lei$primary] &&
       max(colSums(M))==lei$n_largest[lei$primary] && all(M>=0))
    verify("State-cluster fractions",all(abs(mix$n/states$nuclei[match(mix$state,states$state)]-
       mix$fraction_of_state)<1e-10))
    write_audit(data.frame(state=states$state,unclass(M),total=unname(rowSums(M)),row.names=NULL,check.names=FALSE),
                "Figure1d_state_by_cluster.csv")
    # Original 50-gene panel and expanded 49-gene network are distinct.
    # Preserve S22 row order. CTSD is absent from the matrix, so never encode it as 0.
    ol <- ex20$gene[ex20$scope=="All"]
    geno <- ex20[match(paste(rep(scopes,each=50),rep(ol,3),sep="|"),key(ex20)),]
    verify("S22 completeness",length(ol)==50 && length(unique(ol))==50 && nrow(geno)==150 &&
           setequal(geno$gene[!geno$feature_present],"CTSD"))
    elig50 <- matrix(geno$pass,nrow=3,byrow=TRUE,dimnames=list(scopes,ol))
    pc50 <- matrix(100*geno$n_CPM_pass/geno$n,3,byrow=TRUE,dimnames=list(scopes,ol))
    verify("Eligibility including non-target genes",rowSums(elig50,na.rm=TRUE)==c(34,24,18))
    verify("Paired expression eligibility",sum(elig50[2,]&elig50[3,],na.rm=TRUE)==18)
    verify("S22 missing status",all(is.na(pc50[,"CTSD"])) && sum(is.na(pc50))==3)
    verify("Five-transcript reconciliation",all(elig50[,genes]==t(passed)))
    write_audit(data.frame(geno,percent_above_CPM=as.vector(t(pc50))),
                "FigureS1e_original_panel.csv")
    # Palette and vector helpers. All positions in 1/72 inch.
    marine <- "#156593"; jade <- "#027D75"; amber <- "#BE502B"
    muted <- "#577081"; steel <- "#6C879C"; ice <- "#E1EBEF"
    bcols <- c("#346C9D","#428685","#007766","#354C87","#BE502B","#745492","#38677D")
    dcols <- c("#4579AB","#23A397","#885797")
    mapcols <- c("#285EA5","#36A28A","#C05024","#7F5CAA","#D99B1F","#BC3675",
                 "#568834","#2D405D","#0D9FC1","#983E30","#B07BBD","#86714F")
    ccols <- c("#227E82","#D47343","#4F66B0","#C44974","#8EA636","#8E62A8",
               "#E6A12D","#2A9EC2","#784E40","#C479B9","#5B7853","#465577","#B33432")
    fade <- function(cc,amt) grDevices::adjustcolor(cc,alpha.f=amt)
    polygon2 <- function(x,y,col,edge=NA,lwd=.5)
      grid.polygon(ux(x),uy(y),gp=gpar(fill=col,col=edge,lwd=lwd,linejoin="round"))
    bez <- function(x,y,col=ink,wd=1,tip=TRUE) {
      t <- seq(0,1,length.out=64)
      m <- cbind((1-t)^3,3*t*(1-t)^2,3*t^2*(1-t),t^3)
      path(drop(m%*%x),drop(m%*%y),col,wd,tip)
    }
    wedge <- function(x,y,r,R,a,b,fill) {
      t <- seq(a,b,length.out=max(8,ceiling(abs(b-a))))*pi/180
      polygon2(x+c(R*cos(t),r*cos(rev(t))),y+c(R*sin(t),r*sin(rev(t))),fill)
    }
    diamond <- function(x,y,r,fill,edge=NA,lwd=1)
      polygon2(x+c(0,1,0,-1)*r,y+c(-1,0,1,0)*r,fill,edge,lwd)
    # 8. Figure 1a. Route topology from reaction IDs above. Only the three
    # NAD-consuming reaction families are drawn on a common return path.
    metab <- function(){

      # Main biosynthetic spine and the QA-to-NAD turnaround
      route <- function(x,y,u,v,c=jade) path(c(x,u),c(y,v),c,1.6,TRUE)
      enz <- function(x,y,s,c=dark,ital=TRUE) txt(x,y,s,7.55,c,TRUE,italic=ital)
      pool <- function(x,y,s,fc,tc=white,r=12,sz=8.55) {
        dot(x,y,r,fc);txt(x,y,s,sz,tc,TRUE)
      }
      side <- function(x,y,s,w=28,c=marine) {
        rect(x-w/2,y-7,w,14,fade(c,.105),edge=fade(c,.43),lwd=.65,r=7)
        txt(x,y,s,7.85,c,TRUE)
      }
      # Left-to-right entry; the core chain turns down the right side.
      route(39,42,99,42);enz(69,34,"IDO1/2, TDO2")
      route(126,42,202,42);enz(164,34,"AFMID")
      route(216,55,216,71);enz(234,63,"KMO")
      route(216,97,216,113);enz(234,105,"KYNU")
      route(216,141,216,156);enz(234,148.5,"HAAO")
      route(216,184,216,199)
      route(203,212,161,212);enz(182,204,"QPRT",bcols[4])
      route(132,212,93,212);enz(113,204,"NMNAT",bcols[4],FALSE)
      route(78,197,78,174);enz(100,186,"NADSYN1",bcols[4])
      # Diversions into the transaminase and decarboxylase products.
      bez(c(205,186,184,162),c(48,54,69,69),marine,1.12)
      enz(173,55,"KAT",marine,FALSE)
      bez(c(204,183,178,161),c(87,91,109,109),marine,1.12)
      enz(173,94,"KAT",marine,FALSE)
      route(201.5,170,161,168,marine);enz(181,162,"ACMSD",marine)
      route(146,191.5,146,198,marine);enz(171,186,"NAPRT",marine)
      # Salvage. The two incoming paths join at the same NMN pool.
      bez(c(60,42,13,23),c(153,153,124,102),grey,1.2)
      route(37,88,65,88,amber);enz(51,79,"NAMPT",amber)
      route(78,101,78,135,amber);enz(99,118,"NMNAT",amber,FALSE)
      bez(c(102,96,92,87),c(66,66,70,78),amber,1.1)
      enz(82,60,"NMRK",amber,FALSE)
      bez(c(66,46,27,27),c(168,180,182,202),violet,1.18)
      enz(26,176,"NADK",violet)
      pool(26,42,"Trp",bcols[1],r=12)
      pool(113,42,"NFK",bcols[1])
      pool(216,42,"Kyn",jade)
      pool(216,84,"3-HK",jade,r=12.3,sz=8.15)
      pool(216,127,"3-HAA",jade,r=13.4,sz=7.6)
      pool(216,170,"ACMS",jade,r=13.1,sz=7.7)
      pool(216,212,"QA",jade)
      pool(146,212,"NaMN",bcols[4],r=13.4,sz=7.9)
      pool(78,212,"NAAD",bcols[4],r=13.2,sz=7.7)
      pool(24,88,"NAM",amber)
      pool(78,88,"NMN",amber)
      side(113,66,"NR",21,amber)
      side(148,69,"KYNA",28)
      side(146,109,"XA",26)
      side(146,168,"AMS",27)
      side(146,184,"NA",21)
      side(27,211,"NADP⁺",34,violet)
      dot(78,155,20.3,white,ink,.85);pool(78,155,"NAD⁺",ink,r=17.8,sz=11.6)
      txt(46,120,"NADases\nPARPs\nSirtuins",7.1,grey,FALSE)
      dot(14,237,2.65,jade);txt(20,237,"De novo",7.95,grey,TRUE,"left")
      dot(75,237,2.65,amber);txt(81,237,"Salvage",7.95,grey,TRUE,"left")
      dot(134,237,2.65,marine);txt(140,237,"Side routes",7.95,grey,TRUE,"left")
    }



    # 9. Circular coverage map. Consecutive blocks B1...B7, one sector per gene.
    # Each dataset gets an independent binary track. There is no effect-size scale.
    atlas <- function(){

      cx <- 378; cy <- 128.5; gap <- 3.2; step <- (360-7*gap)/49
      rcol <- c("#2277A6","#049C87","#8A65A9")
      phi <- -90+gap/2; k <- 1
      for (b in 1:7) {
        lo <- phi; hi <- lo+totals[b]*step
        wedge(cx,cy,44,55,lo,hi,bcols[b])
        mid <- (lo+hi)/2
        txt(cx+49.6*cos(mid*pi/180),cy+49.6*sin(mid*pi/180),blocks[b],7.55,white,TRUE)
        for(j in seq_len(totals[b])){
          th <- phi+step/2; t <- th*pi/180
          for(h in 1:3){
            ri <- 56+(h-1)*7.45
            wedge(cx,cy,ri,ri+6.65,phi+.30,phi+step-.30,
                  if(presence[k,h])rcol[h] else "#E4EBEF")
          }
          if(shared[k])wedge(cx,cy,78.7,81.1,phi+.2,phi+step-.2,ink)
          key <- network$gene[k]; target <- key %in% genes
          flip <- cos(t)<0
          labcol <- if(key=="NAMPT") amber else if(target) dark else ink
          txt(cx+83.5*cos(t),cy+83.5*sin(t),key,
              if(target)7.95 else 7.63,labcol,target,if(flip)"right" else "left",
              TRUE,-th+if(flip)180 else 0)
          phi <- phi+step
          k <- k+1
        }
        phi <- phi+gap
      }
      txt(cx,cy-25,sprintf("%d / %d",sum(shared),length(shared)),13.4,ink,TRUE)
      txt(cx,cy-12.5,"shared genes",7.75,muted,TRUE)
      seg(cx-28,cy-5,cx+28,cy-5)
      for(j in 1:3){
        yt <- cy+4+(j-1)*10.7
        dot(cx-29,yt,2.65,rcol[j])
        txt(cx-23,yt,studies[j],7.2,grey,FALSE,"left")
        txt(cx+30,yt,sum(presence[,j]),7.55,ink,TRUE,"right")
      }
    }
    # Branch counts are outside the circle so every label remains horizontal.
    branch_key <- function() {
      nm <- c("Entry","KAT","Oxidation","Synthesis","Salvage","NAD⁺ use","Redox")
      txt(411,30,"Branch",7.2,ink,TRUE,"left")
      txt(502,30,"Shared / total",6.72,ink,TRUE,"right")
      seg(411,37,502,37)
      for(j in 1:7) {
        y <- 47.5+(j-1)*17.5
        rect(411,y-5.45,14.2,10.9,bcols[j],r=1.1)
        txt(418.1,y,blocks[j],6.75,white,TRUE)
        txt(430,y,nm[j],7.02,if(j==5)amber else ink,TRUE,"left")
        txt(501.8,y,paste(counts[j,4],totals[j],sep=" / "),7.1,if(j==5) amber else ink,TRUE,"right")
      }
      seg(411,162.5,502,162.5)
      rect(412,169.6,6.4,6.4,ink); txt(423,172.8,"Shared by all three",6.9,grey,FALSE,"left")
      rect(412,182.1,6.4,6.4,"#E4EBEF");txt(423,185.3,"Not eligible",6.9,grey,FALSE,"left")
    }
    # 10. Four disjoint eligibility sets among the 378 all-state donors.
    upset <- function(){
      headp(7,347,"f","Eligibility for paired analysis")
      txt(207,347,sprintf("≥20 nuclei  ·  n = %d",sum(sets)),6.8,grey,TRUE,"right")
      for (k in 1:3){
        x <- c(9,77,147)[k]
        rect(x,355,5.8,5.8,dcols[k],r=.6)
        txt(x+9.5,357.9,dx[k],6.9,grey,FALSE,"left")
      }
      x <- c(52,96.5,141,185.5)
      base <- 427; step <- .395
      fy <- function(n)base-step*n
      for(tick in c(0,50,100,150)){
        seg(30,fy(tick),207,fy(tick),if(tick==0)steel else line,.68)
        txt(25,fy(tick),tick,6.55,muted,FALSE,"right")
      }
      for(i in 1:4){
        hi <- cumsum(sets[,i])
        for(j in 1:3){
          ht <- sets[j,i]*step
          y <- fy(hi[j])
          rect(x[i]-12.6,y,25.2,ht,dcols[j])
          if(ht >= 6.7)txt(x[i],y+ht/2,sets[j,i],6.35,white,TRUE) else {
            seg(x[i]-12.5,y+ht/2,x[i]-15.5,y+ht/2,dcols[j],.7)
            txt(x[i]-18,y+ht/2,sets[j,i],6.38,dcols[j],TRUE)
          }
        }
        rect(x[i]-8.5,fy(hi[3])-8.3,17,7.9,white)
        txt(x[i],fy(hi[3])-4.75,hi[3],7.55,if(i==1)dark else ink,TRUE)
      }
      yy <- c(435,445.1)
      for(j in 1:2) {
        rect(30,yy[j]-4.4,177,8.8,if(j==1)faint else "#F6F8FA")
        txt(25,yy[j],c("MG0","MG2")[j],6.8,ink,TRUE,"right")
      }
      seg(x[1],yy[1],x[1],yy[2],teal,1.6)
      for(i in 1:4)for(j in 1:2){
        active <- i==1 || i==j+1
        dot(x[i],yy[j],if(active)2.65 else 2.3,if(active)if(i==1)teal else ink else white,
           if(active)NA else "#ADC0CC",.85)
      }
      txt(8,458,"≥20 nuclei per state",7.05,dark,TRUE,"left")
      txt(207,458,sprintf("%d / %d  (%.1f%%)",sum(both),sum(sets),100*sum(both)/sum(sets)),7.22,dark,TRUE,"right")
      txt(8,470,"≥50 nuclei per state",6.97,grey,FALSE,"left")
      txt(207,470,paste(pop$total[4],"donors"),6.97,grey,TRUE,"right")
    }
    # 11. Counts printed below the dots are CPM-pass out of detected.
    # Positions use the total for the column, including libraries with zero counts.
    gates <- function(){
      headp(220,347,"g","Transcript detection and expression thresholds")
      dot(223,358,2.35,white,ink,1.05); txt(229,358,"Detected",6.85,grey,FALSE,"left")
      dot(275,358,2.35,teal);txt(281,358,"CPM, eligible",6.85,grey,FALSE,"left")
      diamond(343,358,2.7,amber);txt(349,358,"CPM, ineligible",6.85,grey,FALSE,"left")
      seg(419,353.6,419,362.4,grey,.9,2)
      txt(425,358,"Minimum fraction",6.85,grey,FALSE,"left")
      xs <- c(324,396,468); span <- 58.5; ys <- seq(383,455,by=18)
      den <- as.numeric(mat("n")[1,])
      txt(221,371,"Gene",6.85,grey,TRUE,"left")
      txt(273,371,"Nuclei (%)",6.55,grey,TRUE)
      for(i in 1:5) {
        if(i%%2==1)rect(219,ys[i]-5.2,284,16.9,faint,r=.7)
        txt(221,ys[i]+3.05,genes[i],7.3,if(i==5)amber else ink,TRUE,"left",TRUE)
        txt(273,ys[i]+3.05,sprintf("%.1f",nucleus$pct_positive[i]),6.94,ink,TRUE)
      }
      for(j in 1:3){
        u <- xs[j]-span/2
        scale <- span/den[j]
        txt(xs[j],371,sprintf("%s  (n = %d)",c("All","MG0","MG2")[j],den[j]),6.95,ink,TRUE)
        for(i in 1:5){
          y <- ys[i]
          v <- u+scale*at_cut[i,j];w <- u+scale*observed[i,j]
          seg(u,y,u+span,y,"#D0DCE2",.9);seg(v,y,w,y,steel,1.6)
          xm <- u+scale*minimum[j]
          seg(xm,y-4.4,xm,y+4,grey,.85,2)
          same <- w-v<4.4
          dot(w,y,if(same)3.05 else 2.4,white,ink,.9)
          if(passed[i,j])dot(v,y,if(same)1.75 else 2.3,teal) else diamond(v,y,2.6,amber)
          txt(xs[j],y+7.65,sprintf("%d of %d",at_cut[i,j],observed[i,j]),6.38,
              if(passed[i,j])dark else ink,passed[i,j])
        }
      }
      txt(220,474,"Each scale spans 0–100%. Counts show libraries at the CPM cutoff out of those detected.",6.38,grey,FALSE,"left")
    }
    # Original states and alternative labels describe the same nuclei.
    main_plate <- function(){
      new_page()
      headp(7,9.8,"a","Tryptophan and NAD⁺ metabolism")
      headp(221,9.8,"b","Coverage of 49 metabolic genes")
      sc <<- .816
      on.exit({ sc <<- 1 },add=TRUE)
      metab(); atlas()
      sc <<- 1
      branch_key()
      seg(7,201,503,201)
      # Draw both images before annotation to avoid obscuring neighboring text.
      umap_layer(original,79,270,105)
      umap_layer(alternate,429,270,106)
      axes(15,286);axes(362,307)
      headp(7,211.3,"c","Published microglial states")
      headp(168,211.3,"d","State–cluster correspondence")
      headp(350,211.3,"e","Reclustering without panel genes")
      river()
      txt(83,329,"12 states  ·  423 donors",7.18,grey,TRUE)
      txt(256,329,paste0(commas(sum(M))," nuclei  ·  ribbon width = count"),6.88,grey)
      txt(427,329,sprintf("%d clusters  ·  Leiden %.1f  ·  ARI %.3f",ncol(M),
            lei$resolution[lei$primary],lei$ARI_to_MG[lei$primary]),6.73,grey,TRUE)
      seg(7,336.8,503,336.8)
      upset();gates();seg(213.8,351,213.8,474)
    }

    # 12. Two archived UMAPs and a quantitative cross-tabulation.
    # The embedding rasters are unmodified. Labels use the archived anchors.
    umap_layer <- function(m,xc,yc,ht) {
      ww <- ht*m$ratio
      grid.raster(m$img,ux(xc),uy(yc),width=ux(ww),height=ux(ht),interpolate=TRUE)
      lab <- m$labels
      x <- xc+ww*(lab$x_fraction-.5);y <- yc+ht*(lab$y_fraction-.5)
      for(t in seq(0,2*pi,length.out=13)[-1])
        txt(x+.66*cos(t),y+.66*sin(t),lab$label,6.45,white,TRUE)
      txt(x,y,lab$label,6.45,ink,TRUE)
    }
    axes <- function(x,y) {
      seg(x,y,x+13,y,grey,1);seg(x,y,x,y-13,grey,1)
      txt(x+7.5,y+5,"UMAP 1",6.05,grey)
      txt(x-5,y-7,"UMAP 2",6.05,grey,rot=90)
    }

    # Node and ribbon heights use a common nuclei-per-point conversion.
    # Row order follows the largest entry in each state to reduce crossings.
    # This changes presentation order only; all 156 cells remain in the CSV.
    ribbon_order <- order(max.col(M,ties.method="first"),-rowSums(M))
    pct <- sweep(unclass(M),1,rowSums(M),"/")*100
    verify("Within-state shares",all(abs(rowSums(pct)-100)<1e-9))
    verify("Published leading clusters",colnames(M)[max.col(M,ties.method="first")]==states$leading_cluster)
    verify("Published leading shares",abs(apply(pct,1,max)-100*states$leading_fraction)<1e-8)
    verify("Unique largest cell in each row",apply(M,1,function(row)sum(row==max(row)))==1)
    tt <- ribbon_order
    write_audit(data.frame(state=states$state[tt],pct[tt,],leading_cluster=states$leading_cluster[tt],
      leading_percent=100*states$leading_fraction[tt],check.names=FALSE,row.names=NULL),
      "FigureS1a_within_state_percent.csv")
    exported <- read.csv(file.path(out,"Audit","FigureS1a_within_state_percent.csv"),check.names=FALSE)
    verify("Exported heatmap 12 by 13",nrow(exported)==12 &&
       identical(names(exported),c("state",C,"leading_cluster","leading_percent")) &&
       all(abs(as.matrix(exported[C])-pct[tt,])<1e-8))
    river <- function() {
      ord <- ribbon_order
      matx <- M[ord,,drop=FALSE]
      colL <- mapcols[ord]
      lo <- 221; hi <- 320; fac <- (hi-lo-12*2.1)/sum(matx)
      gapL <- 12*2.1/11;gapR <- 2.1
      leftH <- rowSums(matx)*fac;rightH <- colSums(matx)*fac
      leftT <- lo+cumsum(leftH)-leftH+gapL*0:11
      rightT <- lo+cumsum(rightH)-rightH+gapR*0:12
      x0 <- 195; x1 <- 319
      t <- seq(0,1,length.out=55); x <- x0+(x1-x0)*t
      g <- 3*t^2-2*t^3
      links <- list()
      for(i in 1:12) for(j in 1:13) {
        n <- matx[i,j]
        if(n==0)next
        yl <- leftT[i]+sum(matx[i,seq_len(j-1)])*fac
        yr <- rightT[j]+sum(matx[seq_len(i-1),j])*fac
        links[[length(links)+1]] <- c(i,j,yl,yr,n)
      }
      ll <- do.call(rbind,links)
      for (k in order(ll[,5],decreasing=FALSE)){
        i <- ll[k,1];j <- ll[k,2];h <- ll[k,5]*fac
        yt <- ll[k,3]+(ll[k,4]-ll[k,3])*g
        polygon2(c(x,rev(x)),c(yt,rev(yt)+h),
                 fade(colL[i],if(ll[k,5]>=500).65 else .33))
      }
      # Keep thin real ribbons. Only the label baselines are repelled.
      separate <- function(y,sep=7.6) {
        for (j in seq.int(length(y)-1,1))
          y[j] <- min(y[j],y[j+1]-sep)
        y
      }
      lpos <- separate(leftT+leftH/2); rpos <- separate(rightT+rightH/2)
      for(i in 1:12) {
        rect(x0-4,leftT[i],4,leftH[i],colL[i])
        seg(x0-4,leftT[i]+leftH[i]/2,x0-7,lpos[i],colL[i],.8)
        txt(x0-8.5,lpos[i],rownames(matx)[i],6.45,ink,TRUE,"right")
      }
      for(j in 1:13) {
        rect(x1,rightT[j],4,rightH[j],ccols[j])
        seg(x1+4,rightT[j]+rightH[j]/2,x1+7,rpos[j],ccols[j],.8)
        txt(x1+8.5,rpos[j],colnames(matx)[j],6.45,ink,TRUE,"left")
      }
    }

    # Supplementary Figure S1. Keep both top panels aligned to the order
    # of the left side of Figure 1d. Rows are states, not time points.
    row_y <- 55.3+12.22*(0:11)
    composition <- function(){
      headp(7,10,"a","Cluster shares within each microglial state")
      shade <- colorRampPalette(c("#F3F6F8","#B4DED7","#64B6AE","#218B85","#185D79","#123954"))(101)
      txt(8,25,"Within-state share",7.05,grey,FALSE,"left")
      txt(99,25,"0%",6.95,grey,FALSE,"right")
      for(k in 0:100)rect(104+k*.96,22,1.4,6,shade[k+1])
      txt(205,25,"100%",6.95,grey,FALSE,"left")
      px <- seq(42,244,length.out=ncol(M))
      for(j in 1:13){
        txt(px[j],39,colnames(M)[j],6.95,ink,TRUE)
        rect(px[j]-7.8,45,15.6,2.6,ccols[j])
      }
      for(i in 1:12){
        u <- ribbon_order[i];y <- row_y[i]
        rect(7.1,y-4.5,2.7,9,mapcols[u])
        txt(31,y,rownames(M)[u],7.05,ink,TRUE,"right")
        for(j in 1:13){
          p <- pct[u,j]
          rect(px[j]-7.87,y-5.5,15.74,11,shade[round(p)+1L])
          if(colnames(M)[j]==states$leading_cluster[u])
            txt(px[j],y,sprintf("%.0f",p),7.5,if(p>52)white else ink,TRUE)
        }
      }
      txt(7,204,"Numbers show the largest share in each row (%).",6.97,grey,FALSE,"left")
    }
    states_plot <- function(){
      headp(265,10,"b","Donor coverage across microglial states")
      for(k in 1:3) {
        r <- c(.25,.50,.75)[k]; x <- c(270,304,338)[k]
        dot(x,25,5*sqrt(r),steel)
        txt(x+7,25,paste0(100*r,"%"),6.95,grey,FALSE,"left")
      }
      txt(366,25,"≥20 per state",6.9,muted,FALSE,"left")
      txt(503,25,"423 donors",7.05,ink,TRUE,"right")
      xx <- c(360,392,425)
      for (j in 1:3)txt(xx[j],39,dx[j],7.0,dcols[j],TRUE)
      txt(266,39,"State",7.1,grey,TRUE,"left")
      txt(317,39,"Nuclei",7.1,grey,TRUE)
      txt(461,39,"≥20",7.15,ink,TRUE); txt(492,39,"≥50",7.15,ink,TRUE)
      seg(266,46,503,46)
      for (ii in 1:12) {
        i <- ribbon_order[ii]; y <- row_y[ii]
        if(ii%%2==1) rect(265,y-5.8,238,11.6,faint)
        rect(266,y-4.5,2.7,9,mapcols[i])
        txt(272,y,states$state[i],7.1,ink,i%in%c(1,3),"left")
        w <- 41*states$nuclei[i]/max(states$nuclei)
        rect(298,y-4.55,w,9.1,fade(mapcols[i],.24),r=.45)
        txt(338,y,commas(states$nuclei[i]),7.05,ink,FALSE,"right")
        for(j in 1:3)if(by20[i,j]>0)dot(xx[j],y,5*sqrt(pc20[i,j]/100),dcols[j])
        txt(461,y,sum(by20[i,]),7.25,ink,TRUE)
        txt(492,y,sum(by50[i,]),7.25,grey)
      }
      seg(443,35,443,195)
      txt(266,204,"Donors may meet the threshold in more than one state.",6.97,grey,FALSE,"left")
    }
    resolution <- function(){
      headp(7,224,"c","Agreement with published states")
      txt(8,241,"Resolution",7.2,grey,TRUE,"left")
      txt(70,241,"Clusters",7.2,grey,TRUE)
      txt(131,241,"ARI",7.2,grey,TRUE)
      txt(253,241,"Nuclei per cluster",7.2,grey,TRUE,"right")
      for(i in 1:3) {
        y <- 257+(i-1)*18.7
        z <- lei[i,];cc <- if(i==2)teal else blue
        if(i==2)rect(7,y-8.5,246,17,light,r=1)
        txt(26,y,sprintf("%.1f",z$resolution),7.3,cc,i==2)
        txt(70,y,z$communities,7.3,ink,i==2)
        seg(95,y,148,y,line,1.2)
        end <- 95+53*z$ARI_to_MG/.4
        seg(95,y,end,y,cc,2.25); dot(end,y,2.88,cc,white,.65)
        txt(172,y,sprintf("%.3f",z$ARI_to_MG),7.2,cc,TRUE,"right")
        txt(253,y,paste0(commas(z$n_smallest),"–",commas(z$n_largest)),7.2,ink,FALSE,"right")
      }
      txt(8,310,"Shading marks the resolution used in Figure 1d,e.",6.98,grey,FALSE,"left")
    }
    regional_plot <- function(){
      headp(265,224,"d","Regional datasets")
      dot(389,224,2.8,amber);txt(395,224,"AD",7,grey,FALSE,"left")
      dot(419,224,2.8,blue);txt(425,224,"Control",7,grey,FALSE,"left")
      dot(464,224,2.8,white,muted,.95);txt(470,224,"CTR+",7,grey,FALSE,"left")
      txt(266,241,"Donors with region pairs",7.2,grey,TRUE,"left")
      txt(503,241,"Nuclei retained / total",7.2,grey,TRUE,"right")
      for(i in 1:2) {
        z <- regional[i,];y <- 261.5+(i-1)*29
        txt(266,y,z$accession,7.1,ink,TRUE,"left")
        colors <- c(rep(amber,z$n_AD),rep(blue,z$n_control),
                    rep(white,(z$samples-z$model_samples)/2))
        for(j in seq_along(colors)) {
          cx <- 318+((j-1)%%9)*9.2; yy <- y-4.5+9*((j-1)%/%9)
          dot(cx,yy,3.33,colors[j],if(colors[j]==white)muted else NA,1)
        }
        txt(503,y-3.5,paste0(commas(z$model_nuclei)," / ",commas(z$all_nuclei)),7.3,ink,TRUE,"right")
        rect(410,y+3.8,93,3.3,ice);rect(410,y+3.8,93*z$model_nuclei/z$all_nuclei,3.3,teal)
      }
      txt(266,310,"Each dot represents one donor with paired regions.",6.98,grey,FALSE,"left")
    }
    # Original 50-gene panel. Missing CTSD receives a separate glyph.
    p50 <- function() {
      headp(7,331,"e","Expression coverage in the original 50-gene panel")
      txt(503,331,"18 genes eligible in both states",7.65,dark,TRUE,"right")
      pal <- colorRampPalette(c("#F0F3F5","#BDDCD9","#66B3AD","#1C8186","#214E70"))(101)
      shade <- function(p) pal[1+round(p)]
      txt(8,347,"Libraries meeting the CPM cutoff",7.2,grey,FALSE,"left")
      txt(149,347,"0%",7,grey,FALSE,"right")
      for(k in 0:100)rect(154+1.025*k,344,1.55,6,pal[1+k])
      txt(263,347,"100%",7,grey,FALSE,"left")
      dot(317,347,2.25,white,ink,1);txt(324,347,"Eligible",7.14,grey,FALSE,"left")
      txt(393,347,"×",10,ink,TRUE);txt(400,347,"Not measured",7.14,grey,FALSE,"left")
      xs <- seq(69,477,length.out=50)
      for(i in 1:50) {
        f <- ol[i]%in%genes
        lbl <- if(ol[i]=="NAMPT")amber else if(f)dark else ink
        txt(xs[i]-1.4,387,ol[i],7.0,lbl,f,"left",TRUE,66)
        if(f)rect(xs[i]-3.7,389,7.4,1.8,lbl)
        for(j in 1:3) {
          y <- 402+20.4*(j-1);p <- pc50[j,i]
          if(is.na(p)){
            rect(xs[i]-3.77,y-9.4,7.54,18.8,"#F8F9FB")
            txt(xs[i],y,"×",9.2,muted,TRUE)
          } else {
            rect(xs[i]-3.77,y-9.4,7.54,18.8,shade(p))
            if(elig50[j,i])dot(xs[i],y,1.95,white,ink,.86)
          }
        }
      }
      txt(8,385,"Set",6.8,grey,TRUE,"left")
      txt(38,385,"n",6.8,grey,TRUE,"right")
      txt(62,385,"CPM",6.8,grey,TRUE,"right")
      for(j in 1:3) {
        y <- 402+20.4*(j-1)
        txt(8,y,c("All","MG0","MG2")[j],7.05,ink,TRUE,"left")
        txt(38,y,c("378","113","113")[j],6.6,grey,FALSE,"right")
        txt(62,y,sprintf("%.2f",cuts[j]),6.6,grey,FALSE,"right")
        txt(503,y,sum(elig50[j,],na.rm=TRUE),7.8,dark,TRUE,"right")
      }
      txt(503,385,"Pass",7,teal,TRUE,"right")
      txt(8,466,"Underlining marks the five transcripts in Figure 1g. The original panel differs from the expanded network in Figure 1b.",7.04,grey,FALSE,"left")
    }
    supp_plate <- function(){
      new_page()
      composition();states_plot();resolution();regional_plot();p50()
      seg(7,213,503,213);seg(7,319,503,319)
      seg(259,20,259,195);seg(259,235,259,303)
    }


    # Reading companion for the two densely encoded panels. No new model.
    detail <- function(){
      cairo_pdf(file.path(out,"Audit","Result1_Details_v4.pdf"),width=W/72,
                height=H/72,family=face,bg="white",onefile=TRUE)
      on.exit(dev.off(),add=TRUE)
      new_page()
      txt(12,17,"Figure 1b   /   Gene coverage in three human datasets",13.3,ink,TRUE,"left")
      txt(12,36,"Filled circles mark measurable genes. The order follows the rings clockwise, starting at 12 o’clock.",8.65,grey,FALSE,"left")
      txt(12,52,"Study labels omit the GSE prefix. The final column marks genes measurable in all three datasets.",8.65,grey,FALSE,"left")
      alln <- c("Tryptophan entry","Kynurenine aminotransferases","Oxidation and diversion",
                "NAD⁺ synthesis","Salvage and precursor handling","NAD⁺ utilization","Redox support")
      for(h in 1:2) {
        x0 <- c(12,260)[h]
        y0 <- 93
        g <- if(h==1) seq_len(23) else 24:49
        step <- if(h==1) (351-5*15)/23 else (351-2*15)/26
        rect(x0,65,237,17,ink)
        txt(x0+6,73.5,"Gene",8.1,white,TRUE,"left")
        xx <- x0+c(89,131,172,216)
        txt(xx,73.5,c("148822","160936","99074","Shared"),7.85,white,TRUE)
        for (kk in g) {
          b <- match(network$block[kk],blocks)
          if(kk==min(which(network$block==blocks[b]))) {
            rect(x0,y0-7,237,14,fade(bcols[b],.10))
            txt(x0+5,y0,paste(blocks[b]," ",alln[b]),8.3,bcols[b],TRUE,"left")
            txt(x0+229,y0,paste(counts[b,4],totals[b],sep=" / "),8.4,bcols[b],TRUE,"right")
            y0 <- y0+7.5+step/2
          }
          k <- network$gene[kk]; hit <- k %in% genes
          txt(x0+6,y0,k,8.25,if(hit)bcols[b] else ink,hit,"left",TRUE)
          for (jj in 1:4){
            yes <- coverage[kk,jj]
            cc <- c("#2277A6","#049C87","#8A65A9",ink)[jj]
            dot(xx[jj],y0,2.65,if(yes)cc else white,if(yes)NA else "#A0B1BA",.75)
          }
          seg(x0,y0+step/2,x0+237,y0+step/2,line,.55)
          if(kk==max(which(network$block==blocks[b]))) y0 <- y0+step/2+7.5 else y0 <- y0+step
        }
      }
      seg(12,445,497,445)
      txt(12,457,"Coverage",8.7,teal,TRUE,"left")
      txt(75,457,paste(paste(studies,colSums(presence),sep="  "),collapse="       "),8.6,ink,TRUE,"left")
      txt(497,457,"34 of 49 shared",8.65,dark,TRUE,"right")
      new_page()
      txt(12,17,"Figures 1d and S1a   /   Nuclei by published state and Leiden cluster",13.3,ink,TRUE,"left")
      txt(12,36,"Each cell gives the exact number of nuclei. Shading shows the percentage within each published state.",8.6,grey,FALSE,"left")
      txt(12,51,"Rows follow the ribbons from top to bottom. Each nucleus contributes to one cell.",8.6,grey,FALSE,"left")
      ord <- order(max.col(M,ties.method="first"),-rowSums(M))
      tmp <- M[ord,,drop=FALSE]
      fr <- sweep(tmp,1,rowSums(tmp),"/")*100
      px <- seq(76,443,length.out=13)
      shades <- colorRampPalette(c("#F4F7F8","#A9DBD3","#46AAA1","#147C79","#154462"))(81)
      txt(10,86,"State",8,grey,TRUE,"left")
      txt(497,86,"Total",8,grey,TRUE,"right")
      for(j in 1:13) {
        rect(px[j]-14.5,68,29,5,ccols[j])
        txt(px[j],86,colnames(tmp)[j],8.3,ink,TRUE)
      }
      for(i in 1:12){
        y <- 105+21.3*(i-1)
        rect(10,y-8,4,16,mapcols[ord[i]])
        txt(18,y,rownames(tmp)[i],8,ink,TRUE,"left")
        txt(497,y,commas(sum(tmp[i,])),8.1,ink,TRUE,"right")
        for(j in 1:13) {
          rect(px[j]-14.6,y-10.1,29.2,20.2,shades[min(80,round(fr[i,j]))+1])
          txt(px[j],y,commas(tmp[i,j]),7.8,if(fr[i,j]>41)white else ink,fr[i,j]>=20)
        }
      }
      seg(10,354,498,354)
      txt(10,365,"Total",8.1,ink,TRUE,"left")
      for(j in 1:13)txt(px[j],365,commas(sum(tmp[,j])),7.45,ink,TRUE)
      txt(497,365,commas(sum(tmp)),8.5,dark,TRUE,"right")
      txt(12,393,"Share of state",8.5,grey,TRUE,"left")
      for(j in 0:80)rect(86+j*2.35,388,2.95,10,shades[j+1])
      for(j in seq(0,80,20))txt(86+j*2.35,406,paste0(j,"%"),7.8,grey)
      txt(495,393,"Bold counts indicate ≥20% of a row.",8.4,ink,FALSE,"right")
      seg(12,420,497,420)
      txt(12,436,"Each ribbon represents nuclei with both labels. The two labels describe the same observation.",8.7,ink,TRUE,"left")
      txt(12,455,"Original assignments from the ROSMAP atlas. Reclustered labels use Leiden resolution 1.0.",8.35,grey,FALSE,"left")
    }
    verify("Regional donor pairs",regional$model_samples==2*(regional$n_AD+regional$n_control) &
             regional$samples-regional$model_samples==c(6,0))
    verify("Eligibility of nuclei by group",all(by20<=matrix(pop_matrix[1,],12,3,byrow=TRUE)))
    verify("Matrix margins",all(round(100*observed/mat("n"),8)>=round(100*at_cut/mat("n"),8)))
    detail()


    # 13. Save all formats from the very same drawing functions. Files are
    # written to a fresh directory, leaving the delivered plates unchanged.
    render <- function(nm, type, draw, height_pt) {
      suffix <- switch(type, pdf=".pdf",svg=".svg",png="_300dpi.png",tiff="_600dpi.tiff")
      target <- file.path(out,"Figures",paste0(nm,suffix))
      if (type=="pdf") cairo_pdf(target,width=W/72,height=height_pt/72,family=face,
                                  bg="white",onefile=TRUE,fallback_resolution=600)
      if (type=="svg") svg(target,width=W/72,height=height_pt/72,family=face,onefile=TRUE,
                            bg="white")
      if (type=="png") png(target,width=round(W*300/72),height=round(height_pt*300/72),res=300,
                           bg="white",type="cairo",antialias="gray")
      if (type=="tiff") tiff(target,width=round(W*600/72),height=round(height_pt*600/72),res=600,
                             compression="lzw",bg="white",type="cairo",antialias="gray")
      on.exit(dev.off(),add=TRUE)
      draw()
      invisible(NULL)
    }
    for (fmt in c("pdf","svg","png","tiff")) {
      message("Writing ",fmt)
      render("Figure1_v4",fmt,main_plate,main_h)
      render("FigureS1_v4",fmt,supp_plate,supp_h)
    }
    # Cairo versions differ on the SVG root units. Set the physical canvas in
    # mm while keeping the original viewBox and uniform aspect-ratio scaling.
    for(svgfile in list.files(file.path(out,"Figures"),pattern="[.]svg$",full.names=TRUE)) {
      xml <- readLines(svgfile,warn=FALSE,encoding="UTF-8")
      tag <- grep("^<svg[[:space:]]",xml)
      if(length(tag)==1L && grepl('width="',xml[tag],fixed=TRUE) &&
            grepl('height="',xml[tag],fixed=TRUE) && grepl('viewBox=',xml[tag],fixed=TRUE)) {
        xml[tag] <- sub('width="[^"]+"',sprintf('width="%gmm"',width_mm),xml[tag])
        xml[tag] <- sub('height="[^"]+"',sprintf('height="%gmm"',height_mm),xml[tag])
        writeLines(xml,svgfile,useBytes=TRUE)
      } else warning("SVG size left at device default: ",basename(svgfile))
    }
    figs <- list.files(file.path(out,"Figures"),full.names=TRUE)
    verify("Four formats per figure",length(figs)==8 && all(file.info(figs)$size>1000))
    print_spec <- data.frame(figure=c("Figure 1","Figure S1"),width_mm=width_mm,height_mm=height_mm,
       aspect_ratio="18:17",width_300=round(width_mm*300/25.4),height_300=round(height_mm*300/25.4),
       width_600=round(width_mm*600/25.4),height_600=round(height_mm*600/25.4))
    write_audit(print_spec,"Print_dimensions.csv")
    write_audit(checks,"Checks.csv")
    write_audit(data.frame(file=basename(figs),bytes=file.size(figs),
                           md5=unname(tools::md5sum(figs))),"Rendered_files.csv")
    writeLines(c("AD9 / Result 1 v4 / Frozen Stage 4.9 data",
          paste("Requested font:",face), "Nominal size 180 by 170 mm for both figures. PDF uses integer points.",
          "No new models or tests. Archived UMAP layers, no re-embedding.",
          capture.output(sessionInfo())),file.path(out,"Audit","Session.txt"))
    message("Passed: ",nrow(checks)," checks. Output: ",normalizePath(out,winslash="/"))
    invisible(out)
  }
  main()
})
