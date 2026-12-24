# AD9  |  R source only  |  R03
# Local input directory: AD9_Result3_v2/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Result3_v2.zip
# Archive SHA-256: f32317e278d6b8a9a6b0e553c98af5e804c17552c8b044fb200b7673a6fd67a4
# Original R SHA-256: 16ec012bde7d88a39769b77a34f7b2b48c2b3089753418d4d155a3b789bd14b1
# Input files are external. Retain the complete, unmodified Inputs directory.
# ==============================================================================
# AD9  |  Result 3  |  Figure 3 and Supplementary Figure S3
# Stage 4.9 results and paired counts from the archived Sun PFC checkpoint.
# Rebuild, validate and export all plots. No simulated donor observations.
# Windows: save this script under E:/AD9/ and run in RStudio:
# source("E:/AD9/AD9_Result3_v2.R", encoding = "UTF-8")
# All 18 genes are reconstructed from paired pseudobulk counts with frozen TMM factors.
# See AD9_Result3_v2/Audit/Source_manifest.csv for exact provenance.
# ==============================================================================
local({
  main <- function() {
    suppressPackageStartupMessages(library(grid))
    suppressPackageStartupMessages(library(stats))
    # AD9_ROOT is optional for portable execution. The requested default is E:/AD9/.
    root <- Sys.getenv("AD9_ROOT", unset = "E:/AD9/")
    if (!dir.exists(root)) stop("Missing root directory: ", root)
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    wd0 <- setwd(root)
    on.exit(setwd(wd0), add = TRUE)
    opt0 <- options(OutDec = ".", stringsAsFactors = FALSE, warn = 1)
    on.exit(options(opt0), add = TRUE)
    project <- file.path(root, "AD9_Result3_v2")
    input <- file.path(project, "Inputs")
  local_index <- file.path(input, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="58af9382b9af371811b101cce93bd212")
    stop("Input index differs from the frozen release: ", local_index, call.=FALSE)
    if (!all(capabilities(c("cairo", "png", "tiff"))))
      stop("An R build with Cairo, PNG and TIFF support is required.")
    read_in <- function(filename)
      utils::read.csv(file.path(input, filename), fileEncoding = "UTF-8-BOM",
                      check.names = FALSE, na.strings = c("NA",""), stringsAsFactors = FALSE)
    index <- read_in("MD5.csv")
    stopifnot(nrow(index) == 17L, !anyDuplicated(index$file),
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
    checks <- data.frame(item=character(),status=character(),detail=character())
    verify <- function(item, value, detail="") {
      if (!length(value) || !isTRUE(all(value)))
        stop("Frozen-data audit failed: ",item," (",detail,")")
      checks <<- rbind(checks,data.frame(item=item,status="PASS",detail=detail))
    }
    verify("Input integrity", md==index$md5, "17 input files")


    # 1. Reconstruct the frozen eligibility set and exact paired sign tests.
    near <- function(a,b,tol=1e-9) length(a)==length(b) && length(a)>0 && !anyNA(c(a,b)) && max(abs(a-b)) < tol
    rel <- function(a,b) length(a)==length(b) && all(is.finite(a)) && all(abs(a-b)<=1e-9*pmax(abs(b),1e-100))
    grp <- c("nonAD","earlyAD","lateAD")
    genes <- c("NAMPT","KYNU")
    scn <- read_in("Table_S1_Paired_expression.csv")
    mul <- read_in("Table_S27_Directions_and_multiplicity.csv")
    gates <- subset(read_in("Table_S22_Expression_coverage.csv"),min_nuclei==20 & scope!="All")
    dx <- read_in("Table_S8_Paired_diagnosis.csv")
    joint <- read_in("Table_S25_Paired_phenotypes.csv")
    bands <- read_in("Table_S29_By_group.csv")
    pal0 <- subset(read_in("08_Paired_summary.csv"),min_nuclei==20)
    verify("Complete paired eligibility table",nrow(gates)==100 && all(table(gates$gene)==2) &&
           all(table(gates$scope)==50) && all(gates$n==113) && all(gates$required_n==16))
    go <- subset(gates,pass)
    verify("Passing libraries",nrow(go)==42 && all(go$total_count>=15 & go$n_CPM_pass>=go$required_n))
    eligible <- intersect(go$gene[go$scope=="Paired_MG0"],go$gene[go$scope=="Paired_MG2"])
    verify("Jointly eligible genes",length(eligible)==18 && setequal(eligible,scn$gene) && nrow(scn)==18 && !anyDuplicated(scn$gene))
    verify("Multiple testing records",nrow(mul)==18 && setequal(scn$gene,mul$gene))
    mul <- mul[match(scn$gene,mul$gene),]
    verify("Counts sum to donors",all(scn$n==113 & scn$positive+scn$negative+scn$ties==scn$n) &&
           sum(scn$ties)==1 && scn$gene[scn$ties>0]=="LAMP1" && all(scn$Q1<=scn$median & scn$median<=scn$Q3))
    for(k in c("positive","negative","ties","median","p","q_BH")) verify(paste("S1 and S27",k),rel(scn[[k]],mul[[k]]))
    scn$untied <- scn$n-scn$ties
    test <- function(p,n) {
       b <- binom.test(p,n,.5,alternative="two.sided",conf.level=.95)
       c(p=b$p.value,lo=unname(b$conf.int[1]),hi=unname(b$conf.int[2]))
    }
    checks18 <- t(mapply(test,scn$positive,scn$untied))
    scn$fraction <- scn$positive/scn$untied
    scn$lower <- checks18[,"lo"];scn$upper <- checks18[,"hi"]
    scn$exact <- checks18[,"p"]; scn$BH18 <- p.adjust(scn$exact,"BH")
    scn$BH50 <- p.adjust(c(scn$exact,rep(1,32)),"BH")[1:18]
    for(j in 1:18) verify(paste("Exact sign test",scn$gene[j]),rel(scn$exact[j],scn$p[j]) &&
        rel(scn$BH18[j],scn$q_BH[j]) && rel(scn$BH50[j],mul$q_BH50_sensitivity[j]))
    verify("Exact 95% binomial intervals",near(scn$lower,mul$lower95) && near(scn$upper,mul$upper95) &&
           near(scn$fraction,mul$MG2_higher_non_ties))
    scn$metabolic <- !is.na(scn$rank_abs_median_metabolic)
    met <- subset(scn,metabolic);met <- met[order(-abs(met$median)),]
    sig <- subset(scn,BH18<.05);sig <- sig[order(sig$BH18),]
    verify("Metabolic subset",nrow(met)==8 && near(met$rank_abs_median_metabolic,1:8) &&
           setequal(met$gene,c("NAMPT","NADSYN1","KYNU","PARP1","TXNRD1","NNT","IDH1","IDH2")))
    verify("Screen and sensitivity counts",nrow(sig)==8 && sum(met$BH18<.05)==3 &&
           sum(scn$BH50<.05)==5 && identical(met$gene[met$BH50<.05],"NAMPT"))
    verify("Different ranking criteria",scn$gene[which.max(scn$fraction)]=="APOE" && met$gene[1]=="NAMPT")
    write_audit(scn,"Figure3a_all18.csv")
    write_audit(met,"Figure3b_metabolic8.csv")
    write_audit(sig,"Figure3a_multiplicity.csv")
    # 2. Reconstruct log2 CPM with a joint, library-scaled prior count of 2.
    # The archived TMM normalisation factors are used without re-estimation.
    d <- read_in("ROSMAP_NAMPT.csv")
    verify("Paired PFC donors",nrow(d)==113 && !anyDuplicated(d$id) && all(d$n0>=20 & d$n2>=20) &&
           near(as.numeric(table(factor(d$group,levels=grp))),c(56,39,18)))
    eff <- c(d$lib0*d$nf0,d$lib2*d$nf2)
    prior <- 2*eff/mean(eff)
    val <- log2(1e6*(c(d$count0,d$count2)+prior)/(eff+2*prior))
    verify("Paired NAMPT logCPM",near(val,c(d$log0,d$log2),1e-11))
    delta <- val[114:226]-val[1:113]
    verify("Reconstructed delta",near(delta,d$delta,1e-11),sprintf("max |error| = %.3g",max(abs(delta-d$delta))))
    d$reconstructed_delta <- delta
    ref <- subset(bands,gene=="NAMPT");ref <- ref[match(c("All",grp),ref$stratum),]
    for(st in c(0,2)){
      L <- subset(gates,gene=="NAMPT" & scope==paste0("Paired_MG",st))
      ct <- d[[paste0("count",st)]]; v <- d[[paste0("lib",st)]]*d[[paste0("nf",st)]]
      verify(paste("NAMPT gate MG",st),sum(ct)==L$total_count && sum(ct>0)==L$detected &&
        near(1e7/median(v),L$cpm_cutoff) && sum(ct*1e6/v>=L$cpm_cutoff)==L$n_CPM_pass)
    }
    for(g in c("All",grp)) {
      v <- d[d$group==g | g=="All",]
      a <- subset(ref,stratum==g)
      verify(paste("Donor quantiles",g),near(quantile(v$delta,c(.25,.5,.75)),c(a$Q1,a$median,a$Q3)) &&
           sum(v$delta>0)==a$positive && sum(v$delta<0)==a$negative && nrow(v)==a$n)
      if(g!="All") {
        j <- subset(pal0,group==g & gene=="NAMPT")
        verify(paste("State libraries",g),near(c(sum(v$n0),sum(v$n2),median(v$log0),median(v$log2)),
                  c(j$nuclei_MG0,j$nuclei_MG2,j$median_MG0,j$median_MG2)))
      }
      h <- subset(joint,group==g)
      B <- subset(bands,stratum==g);B <- B[match(genes,B$gene),]
      verify(paste("Joint margins",g),nrow(h)==4 && sum(h$donors)==a$n && all(h$denominator==a$n) &&
        near(c(sum(h$donors[h$NAMPT_higher_in=="MG2"]),sum(h$donors[h$KYNU_higher_in=="MG2"])),B$positive))
      for(m in 1:2) verify(paste("Exact proportions",g,genes[m]),
        near(test(B$positive[m],B$n[m]-B$ties[m])[2:3],c(B$lower95[m],B$upper95[m])))
    }
    tab2 <- function(g) {
      j <- joint[joint$group==g,]
      tab <- xtabs(donors~NAMPT_higher_in+KYNU_higher_in,data=j)
      unclass(tab[c("MG2","MG0"),c("MG0","MG2")])
    }
    jj <- tab2("All");ind <- outer(rowSums(jj),colSums(jj))/sum(jj)
    verify("Joint direction cells",near(c(jj),c(60,10,36,7)) && near(c(jj),c(Reduce("+",lapply(grp,tab2)))))
    verify("Expected cell from margins",near(ind[1,1],96*70/113))
    write_audit(d,"FigureS3d_paired_NAMPT.csv")
    write_audit(data.frame(NAMPT_higher=rep(c("MG2","MG0"),2),KYNU_higher=rep(c("MG0","MG2"),each=2),
        observed=c(jj),expected_under_independence=c(ind)),"Figure3c_joint_counts.csv")
    write_audit(ref,"FigureS3d_group_summary.csv")
    # 3. Selection into the 113 pairs and a separate two-state reclassification.
    elig <- read_in("Table_S35_Paired_eligibility.csv")
    vars <- c("age","male","pmi","nuclei","eff","n_batches")
    elig <- subset(elig,variable%in%vars)
    verify("Standardised mean differences",nrow(elig)==24 &&
      near((elig$mean_in-elig$mean_out)/sqrt((elig$sd_in^2+elig$sd_out^2)/2),elig$SMD))
    verify("PFC comparison populations",all(subset(elig,stratum=="All")$n_in==113) &&
           all(subset(elig,stratum=="All")$n_out==265))
    re <- read_in("Table_S30_Held_out_labels.csv")
    sel <- read_in("23_oof_selection.csv")
    verify("Eligibility overlap after relabelling",near(colSums(sel[,2:6]),c(113,57,52,61,5)) &&
       all(sel$kept+sel$lost==sel$orig & sel$kept+sel$gained==sel$oof))
    verify("Published and remapped signs",nrow(re)==2 && all(re$n==52 & re$both_positive+re$both_negative==re$same_sign &
       re$original_positive_only+re$both_positive==re$published_positive & re$reassigned_positive_only+re$both_positive==re$remap_positive &
       re$remap_negative+re$remap_positive==52 & re$original_positive_only+re$reassigned_positive_only+re$same_sign==52))
    write_audit(elig,"FigureS3a_selection.csv")
    write_audit(sel,"FigureS3b_eligibility.csv")
    write_audit(re,"FigureS3c_reassignment.csv")
    # 4. These are the actual archived matched-yield draws, not new observations.
    draws <- read_in("Equal_nuclei_draws.csv")
    eq <- read_in("PFC_equal_yield.csv")
    qs <- read_in("27_equal_nuclei_summary.csv")
    verify("Draw integrity",nrow(draws)==2000 && all(table(draws$replicate,draws$gene)==1) &&
       all(draws$pos+draws$neg+draws$tie==113) && all(is.finite(draws$median)))
    for(gn in genes){
      w <- draws[draws$gene==gn,]
      for(k in c("pos","neg","tie","median")){
        a <- qs[qs$gene==gn & qs$metric==k,]
        verify(paste("Draw summaries",gn,k),nrow(w)==1000 && near(quantile(w[[k]],c(.025,.5,.975)),
          c(a$pct025,a$median,a$pct975)) && near(mean(w[[k]]>0),a$fraction_gt_zero))
      }
      u <- eq[eq$gene==gn,]
      verify(paste("Equal yield",gn),near(quantile(w$median,c(.025,.5,.975)),c(u$pct025,u$median,u$pct975)) &&
            near(mean(w$median>0),u$fraction_gt_zero))
    }
    write_audit(draws,"Figure3d_draws.csv")
    # 5. Archived HC3 diagnosis contrasts, stratified bootstrap and mixture shifts.
    bs <- read_in("PFC_paired_bootstrap.csv")
    b <- bs[match(c(paste0("Delta_",genes),paste0("Reweight_change_",genes)),bs$term),]
    dx <- subset(dx,group=="lateAD" & gene%in%genes);dx <- dx[match(genes,dx$gene),]
    verify("Bootstrap bounds",all(b$valid==5000 & b$requested==5000 & b$lo<0 & b$hi>0 & b$paired_loo_n==113))
    verify("Calibrated HC3 intervals",all(dx$n==113 & dx$df==94) && near(dx$beta,b$estimate[1:2]) &&
      near(dx$beta-qt(.975,dx$df)*dx$se,dx$lo) && near(dx$beta+qt(.975,dx$df)*dx$se,dx$hi))
    co <- subset(read_in("09_Composition.csv"),group=="lateAD")
    target <- mean(with(subset(d,group=="nonAD"),n2/(n0+n2)))
    verify("NonAD mean MG2 share",near(co$reference_MG2_share,rep(target,6)))
    mix <- data.frame(gene=genes)
    for(k in c("Observed_share","Fixed_nonAD","Fixed_minus_observed")){
      w <- co[co$model==k,];mix[[k]] <- w$beta[match(genes,w$term)]
    }
    mix$lo <- b$lo[3:4]; mix$hi <- b$hi[3:4]
    verify("Composition shifts",near(mix$Fixed_nonAD-mix$Observed_share,mix$Fixed_minus_observed) &&
           near(mix$Fixed_minus_observed,b$estimate[3:4]))
    write_audit(data.frame(dx,boot_lo=b$lo[1:2],boot_hi=b$hi[1:2]),"FigureS3e_group_effects.csv")
    write_audit(mix,"FigureS3f_mixture.csv")




    # 5. Rebuild the complete 18 x 113 matrix from archived paired pseudobulks.
    # The two states shared a normalization. Re-use the effective sizes from
    # the original 16,228-feature matrix; estimating them on 18 genes would
    # alter the contrasts. Neither raw identifiers nor single nuclei are needed.
    pairs <- read_in("Paired_18_counts.csv")
    nr <- nrow(scn); nn <- nrow(d)
    verify("Unique donor by gene records", nrow(pairs)==nr*nn &&
      setequal(d$id,pairs$id) && setequal(scn$gene,pairs$gene) &&
      all(table(pairs$gene,pairs$id)==1L) &&
      all(pairs$MG0>=0 & pairs$MG2>=0 & pairs$MG0%%1==0 & pairs$MG2%%1==0))
    pairs <- pairs[order(match(pairs$id,d$id),match(pairs$gene,scn$gene)),]
    rownames(pairs) <- NULL
    to_mat <- function(z) matrix(z,nr,nn,dimnames=list(scn$gene,d$id))
    cc0 <- to_mat(pairs$MG0);cc2 <- to_mat(pairs$MG2)
    verify("Independent NAMPT extraction matches 226 counts",near(cc0["NAMPT",],d$count0) &&
           near(cc2["NAMPT",],d$count2))
    logmat <- log2(1e6*sweep(sweep(cbind(cc0,cc2),2,prior,"+"),2,eff+2*prior,"/"))
    l0 <- logmat[,1:nn]; l2 <- logmat[,nn+(1:nn)]; D <- l2-l0
    # A double zero has the same analytic prior-only value in both libraries.
    # Remove only floating-point residue for those known analytical ties.
    dbl <- cc0==0 & cc2==0
    verify("Only one pair has two zero counts",sum(dbl)==1 && sum(dbl["LAMP1",])==1 &&
        max(abs(D[dbl]))<1e-12 && min(abs(D[!dbl]))>1e-12)
    D[dbl] <- 0
    verify("Exact donor match",near(D["NAMPT",],delta,1e-11))
    for(s in c(0,2)) {
      count <- if(s==0) cc0 else cc2
      E <- if(s==0) eff[1:nn] else eff[nn+1:nn]
      g <- gates[gates$scope==paste0("Paired_MG",s),]; g <- g[match(scn$gene,g$gene),]
      verify(paste("18-gene filters MG",s),near(rowSums(count),g$total_count) &&
             near(rowSums(count>0),g$detected) && near(rowSums(sweep(count,2,E,"/")*1e6>=1e7/median(E)),g$n_CPM_pass))
    }
    diffs <- apply(D,1,quantile,c(.25,.5,.75))
    for(j in 1:nr){
      a <- scn[j,];v <- D[j,]; test1 <- test(sum(v>0),sum(v!=0))
      verify(paste("Raw counts to paired results",a$gene),near(diffs[,j],c(a$Q1,a$median,a$Q3),1e-11) &&
        sum(v>0)==a$positive && sum(v<0)==a$negative && sum(v==0)==a$ties &&
        rel(test1[1],a$exact) && near(test1[2:3],c(a$lower,a$upper)))
    }
    for(g in c("All",grp)){
      ix <- which(d$group==g | g=="All")
      tmp <- table(factor(sign(D["NAMPT",ix]),levels=c(1,-1)),factor(sign(D["KYNU",ix]),levels=c(-1,1)))
      verify(paste("Joint signs rebuilt",g),near(c(tmp),c(tab2(g))))
      for(gn in genes){
        a <- bands[bands$stratum==g & bands$gene==gn,]
        v <- D[gn,ix]
        verify(paste("Stratum quartiles and counts",gn,g),near(quantile(v,c(.25,.5,.75)),c(a$Q1,a$median,a$Q3)) &&
               sum(v>0)==a$positive && sum(v<0)==a$negative)
      }
    }
    sm <- subset(scn,!metabolic)
    row_ids <- c(met$gene,sm$gene[order(-sm$median)])
    col_ids <- order(match(d$group,grp),D["NAMPT",],d$id)
    pdata <- data.frame(pairs,group=rep(d$group,each=nr),log0=c(l0),log2=c(l2),delta=c(D),
      row=match(pairs$gene,row_ids),column=match(pairs$id,d$id[col_ids]))
    write_audit(pdata[order(pdata$column,pdata$row),],"Figure3a_source_long.csv")
    write_audit(data.frame(gene=row_ids,D[row_ids,col_ids],check.names=FALSE),"Figure3a_heatmap.csv")
    write_audit(data.frame(column=seq_len(nn),id=d$id[col_ids],group=d$group[col_ids],
          NAMPT=D["NAMPT",col_ids],KYNU=D["KYNU",col_ids]),"Figure3c_joint_donors.csv")
    verify("2034 distinct heatmap cells",nrow(pdata)==2034 && all(table(pdata$column,pdata$row)==1))
    verify("All draws uniquely indexed",all(sort(unique(draws$replicate))==seq_len(1000)) &&
           all(table(draws$gene)==1000) && identical(as.integer(sapply(genes,function(gn)
           sum(draws$median[draws$gene==gn]>0))),c(1000L,57L)))
    message("Rebuilt ",length(D)," donor-gene differences. Max absolute error of medians = ",
            signif(max(abs(diffs[2,]-scn$median)),3))

    # 6. Graphic primitives. Coordinates are in 1/72-inch units from top left.
    #    All plates have the same width. Two plates retain the Figure 2 palette and 18:17 aspect ratio.
    width_mm <- 180; height_mm <- 170
    # Both figures use the same 18:17 width:height ratio. Target size is in mm.
    W <- width_mm*72/25.4; H <- 478
    main_h <- supp_h <- height_mm*72/25.4
    verify("Print aspect ratio",abs(W/main_h - 18/17) < 1e-10 && main_h==supp_h)
    # Uniform scale for data glyphs and text. Distances and radii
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
    # Helpers keep text, markers and linework in vector form in both figure PDFs.
    fmt <- function(x,d=3,plus=FALSE) {
      z <- formatC(x,digits=d,format="f",flag=if(plus)"+" else "")
      chartr("-","−",z)
    }
    prob <- function(x) ifelse(x>=.9995,"1.00",sub("^0","",fmt(x)))
    rng <- function(l,h,d=3) paste0("[",fmt(l,d),", ",fmt(h,d),"]")
    scaler <- function(from,to) function(z) to[1]+(z-from[1])*diff(to)/diff(from)
    diamond <- function(x,y,r,fill,edge=NA,lwd=.7) grid.polygon(
      ux(x+c(0,r,0,-r)),uy(y+c(-r,0,r,0)),gp=gpar(fill=fill,col=edge,lwd=lwd))
    marker <- function(x,y,group,r=2.2){
       if(group=="AD") diamond(x,y,r*1.24,rust,white,.55) else dot(x,y,r,blue,white,.55)
    }
    stripe <- function(y) seg(8,y,W-8,y,line,.73)
    whisk <- function(u,v,y,col=ink,h=1.65,lw=1.03){
      seg(u,y,v,y,col,lw);seg(u,y-h,u,y+h,col,.75);seg(v,y-h,v,y+h,col,.75)
    }


    # Colour conventions shared with Result 2. Clip the colour scale only.
    poly <- function(x,y,fill,edge=NA,lwd=.6) grid.polygon(ux(x),uy(y),gp=gpar(fill=fill,col=edge,lwd=lwd,linejoin="round"))
    tint <- function(col,f=.2) rgb(t(col2rgb(col)*f+255*(1-f)),maxColorValue=255)
    alpha <- function(cl,a) adjustcolor(cl,alpha.f=a)
    nam <- subset(scn,gene=="NAMPT"); accent <- c(NAMPT=rust,KYNU=teal)
    gcolors <- setNames(colours,grp)
    expo <- function(x) {
      if(x>=.001) return(sub("^0","",fmt(x,4)))
      m <- floor(log10(x));paste0(fmt(x/10^m,2)," × 10",chartr("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹",as.character(m)))
    }
    lab <- function(x,y,s,sz=7,cl=grey,b=FALSE,adj="centre")txt(x,y,s,sz,cl,b,adj)
    gene_cl <- function(gn) if(gn%in%genes)accent[[gn]] else ink
    gene_lab <- function(x,y,gn,sz=7.1,adj="left",b=TRUE,cl=gene_cl(gn))txt(x,y,gn,sz,cl,b,adj,TRUE)
    tri <- function(x,y,r,fill,edge=white,lwd=.4)poly(x+c(-r,0,r),y+c(.8,-1.1,.8)*r,fill,edge,lwd)
    marks <- function(x,y,i,r=1.9){
      if(i==1)dot(x,y,r,colours[i],white,.48)
      if(i==2)diamond(x,y,1.26*r,colours[i],white,.48)
      if(i==3)tri(x,y,1.15*r,colours[i],white,.48)
    }
    clmap <- function(x,lim,cols){
      zz <- pmax(0,pmin(1, (x+lim)/(2*lim)))
      ramp <- colorRamp(cols)(zz)
      rgb(ramp[,1],ramp[,2],ramp[,3],maxColorValue=255)
    }
    heatcols <- c("#153D73","#497FBA","#ABC9DF","#FBFAF6","#F1B69B","#CD5B39","#7C1C30")
    tiles <- function(x) clmap(x,2,heatcols)
    grade <- function(x,y,w,h,cls) {
      m <- length(cls)
      rect(x+(seq_len(m)-1)*w/m,y,w/m+.04,h,cls)
    }
    # Smooth donor densities only on each observed range. No random displacement.
    kde <- function(v,n=300){
       z <- density(v,n=n,bw="nrd0",from=min(v),to=max(v))
       data.frame(value=z$x,density=z$y,height=z$y/max(z$y),bw=z$bw)
    }
    ridges <- lapply(met$gene,function(gn)kde(D[gn,])); names(ridges)<-met$gene
    write_audit(do.call(rbind,lapply(met$gene,function(g) data.frame(gene=g,ridges[[g]]))),"Figure3b_density.csv")
    # Marginal histograms and contours for the two archived series.
    # A bivariate Gaussian kernel uses the normal-reference bandwidth in 2D.
    # Contours mark 25% and 65% of the peak, not coverage or confidence.
    draw_xy <- list()
    draw_xy[[1]] <- list(x=c(.37,.97),y=c(74,98),xt=seq(.4,.9,.1),yt=seq(75,95,5))
    draw_xy[[2]] <- list(x=c(-.31,.12),y=c(29,64),xt=seq(-.3,.1,.1),yt=seq(30,60,10))
    drawdat <- vector("list",2)
    for(k in 1:2) {
      gn <- genes[k]; z <- draws[draws$gene==gn,]; bounds <- draw_xy[[k]]
      gx <- seq(bounds$x[1],bounds$x[2],length.out=141)
      gy <- seq(bounds$y[1],bounds$y[2],length.out=121)
      h <- sapply(z[,c("median","pos")],sd)*nrow(z)^(-1/6)
      mx <- dnorm(outer(gx,z$median,"-")/h[1])
      my <- dnorm(outer(gy,z$pos,"-")/h[2])
      density2 <- tcrossprod(mx,my)
      curves <- contourLines(gx,gy,density2/max(density2),levels=c(.25,.65))
      xc <- hist(z$median,breaks=seq(min(gx),max(gx),length.out=37),plot=FALSE)
      yc <- hist(z$pos,breaks=seq(min(gy)-.5,max(gy)+.5),plot=FALSE)
      verify(paste("Marginal counts and ranges",gn),sum(xc$counts)==1000 &&
        sum(yc$counts)==1000 && min(z$median)>=min(gx) && max(z$median)<=max(gx) &&
        min(z$pos)>=min(gy) && max(z$pos)<=max(gy))
      drawdat[[k]] <- list(z=z,hx=xc,hy=yc,curves=curves)
      write_audit(do.call(rbind,lapply(seq_along(curves),function(i){
        s <- curves[[i]]
        data.frame(gene=gn,path=i,x=s$x,y=s$y,relative_peak=s$level,bw_x=unname(h[1]),bw_y=unname(h[2]))
      })) ,paste0("Figure3d_contours_",gn,".csv"))
      wi <- function(obj,axis) data.frame(axis=axis,start=head(obj$breaks,-1),end=tail(obj$breaks,-1),frequency=obj$counts)
      write_audit(rbind(wi(xc,"draw_median"),wi(yc,"donors_positive")),paste0("Figure3d_margins_",gn,".csv"))
    }
    verify("All joint observations on axes",all(D["NAMPT",]> -1.44 & D["NAMPT",]<3.65 &
           D["KYNU",]> -2.55 & D["KYNU",]<1.55))
    verify("All state observations on axes",all(c(d$log0,d$log2)>3 & c(d$log0,d$log2)<10))
    verify("Colour saturation count",sum(abs(D)>2)==39)
    out_rows <- rbind(data.frame(panel=paste0("3",letters[1:4]),
      data=c("Paired donor differences, two BH families","Metabolic genes, donor densities","NAMPT and KYNU, joint differences","Archived equal-yield resampling"),
      source=c("Paired_18_counts / S1 / S22 / S27","Paired_18_counts / S1","Paired_18_counts / S25","Equal_nuclei_draws / 27_equal_nuclei_summary")),
      data.frame(panel=paste0("S3",letters[1:6]),data=c("Donor selection","Eligibility overlap","Paired signs after reassignment","NAMPT paired expression by group","Adjusted group contrasts","MG2 share sensitivity"),source=c("S35","23_oof_selection","S30","ROSMAP_NAMPT / S29","S8 / PFC_paired_bootstrap","09_Composition / PFC_paired_bootstrap")))
    write_audit(out_rows,"Panel_key_v2.csv")

    # 7. Figure 3. Each column retains the same donor across all rows.
    heat_panel <- function(){
      headp(7,9,"a","Paired expression across 113 donors")
      lab(201,9,"Δ = MG2 − MG0 (log₂ CPM)",7.3,ink,TRUE,"left")
      lab(331,9,"≤−2",6.9,blue,TRUE,"right")
      grade(335,5.7,68,6.5,tiles(seq(-2,2,length.out=100)))
      lab(407,9,"≥2",6.9,rust,TRUE,"left")
      lab(369,9,"0",6.13,ink,TRUE)
      dot(432,9,2.15,teal);lab(438,9,"BH q < .05",7.1,dark,TRUE,"left")
      a <- scn[match(row_ids,scn$gene),]
      gsize <- as.numeric(table(factor(d$group,levels=grp)))
      x0 <- 53;tw <- 2.76; gp <- 3.1
      xs <- x0+(0:(nn-1))*tw+(match(d$group[col_ids],grp)-1)*gp
      yo <- 32.2+(0:17)*8.13+ifelse(a$metabolic,0,3.15)
      lab(14,21,"Gene",7.15,grey,TRUE,"left")
      for(i in 1:3) {
        ii <- which(d$group[col_ids]==grp[i])
        rect(xs[ii[1]],15.9,length(ii)*tw,10.4,colours[i])
        lab(mean(xs[ii])+tw/2,21.1,paste0(grp[i],"  ",length(ii)),7.1,white,TRUE)
      }
      lab(401,21,"Median Δ",7.1,grey,TRUE)
      lab(447.5,21,"Δ > 0",7.1,grey,TRUE)
      lab(475.8,21,"BH18",6.55,grey,TRUE);lab(497.7,21,"BH50",6.55,grey,TRUE)
      fa <- scaler(c(-.30,.8),c(378,425))
      seg(fa(0),28,fa(0),178,line,.96)
      for(i in 1:18) {
        y <- yo[i];gn <- a$gene[i]
        if(i==1||i==2)rect(12,y-3.9,39.5,7.8,tint(gene_cl(gn),.105))
        gene_lab(14,y,gn,6.98,b=a$BH18[i]<.05)
        rect(xs,y-3.93,tw+.015,7.86,tiles(D[gn,col_ids]))
        xx <- fa(a$median[i]);cl <- if(a$median[i]>0)rust else blue
        seg(fa(0),y,xx,y,cl,1.22)
        dot(xx,y,1.85,cl,white,.38)
        lab(447.5,y,paste0(a$positive[i],"/",a$untied[i]),6.94,if(a$BH18[i]<.05)ink else grey,a$BH18[i]<.05)
        for (k in 1:2){
          pass <- c(a$BH18[i],a$BH50[i])[k]<.05
          dot(c(475.8,497.7)[k],y,2.14,if(pass)teal else white,if(pass)teal else "#ABBDC7",.78)
        }
      }
      for(m in 1:2){
        pos <- range(yo[if(m==1)1:8 else 9:18])
        txt(6.6,mean(pos),c("Metabolic","Other genes")[m],6.9,grey,TRUE,rot=90)
      }
      for(v in c(-.25,0,.75)){
        seg(fa(v),178,fa(v),180,grey,.7)
        lab(fa(v),184.4,c("−.25","0",".75")[match(v,c(-.25,0,.75))],6.22)
      }
      lab(53,184.6,"One column per donor, ordered by increasing NAMPT Δ within each group",6.94,grey,FALSE,"left")
      lab(447.5,184.6,"q < .05",6.57,teal,TRUE)
      lab(475.8,184.6,sum(scn$BH18<.05),7.2,teal,TRUE);lab(497.7,184.6,sum(scn$BH50<.05),7.2,teal,TRUE)
    }
    ridge_panel <- function(){
      headp(7,200,"b","Metabolic genes ranked by |median Δ|")
      xx <- scaler(c(-3.55,3.55),c(51,214))
      yy <- 221.5+12.65*(0:7)
      for(tk in -3:3){
         seg(xx(tk),209,xx(tk),315,if(tk==0)grey else "#DFE7EC",if(tk==0).89 else .55,if(tk==0)2 else 1)
         lab(xx(tk),319,fmt(tk,0),6.8)
      }
      lab(234,211.1,"Median",6.95,grey,TRUE)
      for(i in 1:8) {
        gn <- met$gene[i];y <- yy[i];z <- ridges[[i]]
        cl <- if(gn%in%genes)gene_cl(gn) else if(gn=="TXNRD1")violet else "#436E96"
        gene_lab(8,y-2.6,gn,7.1,"left",met$BH18[i]<.05,if(met$BH18[i]<.05)cl else ink)
        seg(51,y,214,y,line,.62)
        u <- xx(z$value);v <- y-9.85*z$height
        poly(c(u,rev(u)),c(v,rep(y,length(u))),tint(cl,.42))
        path(u,v,cl,1.08)
        seg(xx(met$Q1[i]),y,xx(met$Q3[i]),y,cl,2.65)
        diamond(xx(met$median[i]),y,2.35,ink,white,.76)
        lab(234,y-2.6,fmt(met$median[i],3,TRUE),7.08,if(met$BH18[i]<.05)cl else ink,met$BH18[i]<.05)
      }
      lab(65,330,"Δ (log₂ CPM)",7.1,ink,TRUE)
      seg(115,330,132,330,blue,2.65);diamond(123.5,330,2.35,ink,white,.76)
      lab(137,330,"Median and IQR",6.94,grey,FALSE,"left")
    }
    joint_panel <- function(){
      headp(260,200,"c","Joint NAMPT and KYNU differences")
      for(i in 1:3){
        ax <- c(299,357,418)[i];marks(ax,212,i,2.16)
        lab(ax+5.3,212,grp[i],7.05,colours[i],TRUE,"left")
      }
      X <- scaler(c(-1.44,3.65),c(287,490))
      Y <- scaler(c(-2.55,1.55),c(306,228))
      dn <- D["NAMPT",];dk <- D["KYNU",]
      rect(X(0),Y(0),X(3.65)-X(0),Y(-2.55)-Y(0),tint(rust,.055))
      for(v in -1:3){
        seg(X(v),228,X(v),306,if(v==0)grey else line,if(v==0).84 else .56,if(v==0)2 else 1)
        lab(X(v),312,fmt(v,0),6.95)
      }
      for(v in -2:1){
        seg(287,Y(v),490,Y(v),if(v==0)grey else line,if(v==0).84 else .56,if(v==0)2 else 1)
        lab(281,Y(v),fmt(v,0),6.95,grey,FALSE,"right")
      }
      seg(287,306,490,306,grey,.75);seg(287,228,287,306,grey,.75)
      # Marginal ticks preserve exact values.
      seg(X(dn),222,X(dn),226,alpha(rust,.62),.65)
      seg(492,Y(dk),496,Y(dk),alpha(teal,.62),.65)
      for (i in 1:nn) marks(X(dn[i]),Y(dk[i]),match(d$group[i],grp),1.94)
      for(j in 1:4){
        x <- c(296,480,296,480)[j];y <- c(234,234,300,300)[j]
        lab(x,y,c(jj[2,2],jj[1,2],jj[2,1],jj[1,1])[j],8.74,if(j==4)rust else ink,TRUE)
      }
      txt(266,267,"KYNU Δ (log₂ CPM)",7.1,teal,TRUE,rot=90)
      lab(388.5,321,"NAMPT Δ (log₂ CPM)",7.15,rust,TRUE)
      lab(383,331.1,paste0("NAMPT ↑  KYNU ↓     ",jj[1,1]," observed,  ",fmt(ind[1,1],1)," expected under independence"),6.98,ink,TRUE)
    }
    yield_facet <- function(k){
      gn <- genes[k]; col <- accent[gn]; raw <- scn$median[scn$gene==gn]
      a <- drawdat[[k]]; vals <- a$z
      g <- eq[eq$gene==gn,]
      left <- c(31,278)[k];right <- left+193
      lx <- left-19;rx <- right+23
      box <- draw_xy[[k]]
      X <- scaler(box$x,c(left,right));Y <- scaler(box$y,c(447,381))
      gene_lab(lx,359.8,gn,8.2)
      lab(rx,359.8,paste0(commas(sum(vals$median>0))," / 1,000 positive medians"),7.3,col,TRUE,"right")
      rect(X(g$pct025),381,X(g$pct975)-X(g$pct025),66,tint(col,.065))
      for(v in box$yt){
        seg(left,Y(v),right,Y(v),line,.61)
        lab(left-4,Y(v),v,6.85,grey,FALSE,"right")
      }
      for(v in box$xt) {
        seg(X(v),381,X(v),447,if(abs(v)<1e-6)ink else "#DBE3E6",if(abs(v)<1e-6)1.0 else .53,1)
        lab(X(v),453.7,if(abs(v)<1e-6)"0" else fmt(v,1),6.9)
      }
      tx <- a$hx; ty <- a$hy
      hh <- 12.45*tx$counts/max(tx$counts)
      rect(X(head(tx$breaks,-1))+.14,379.4-hh,diff(X(tx$breaks))-.28,hh,tint(col,.71))
      ww <- 19.6*ty$counts/max(ty$counts)
      rect(right+2,Y(tail(ty$breaks,-1))+.16,ww,abs(diff(Y(ty$breaks)))-.32,tint(col,.71))
      seg(X(raw),368.2,X(raw),447,ink,.91,"42")
      seg(X(g$median),380,X(g$median),447,col,1.12,"13")
      dot(X(vals$median),Y(vals$pos),1.06,alpha(col,.31))
      for(p in a$curves){
        path(X(p$x),Y(p$y),white,1.8)
        path(X(p$x),Y(p$y),if(k==1)"#972D1C" else "#005D52",.82)
      }
      seg(left,447,right,447,grey,.77)
      lab((left+right)/2,464.1,"Median Δ per draw (log₂ CPM)",7.15,ink,TRUE)
      lab((left+right)/2,474.5,paste0("Median  ",fmt(g$median,3,TRUE),"      Central 95%  ",rng(g$pct025,g$pct975)),7.19,col,TRUE)
    }
    yield_panel <- function(){
      headp(7,347.3,"d","Equal sampling of 20 nuclei per state per donor")
      seg(247,347.3,261,347.3,ink,.9,"42");lab(264,347.3,"All nuclei",6.93,ink,FALSE,"left")
      seg(309,347.3,323,347.3,teal,1.08,"13");lab(326,347.3,"Median of draws",6.93,grey,FALSE,"left")
      lab(501,347.3,"1,000 draws",7.1,ink,TRUE,"right")
      txt(8.1,413.5,"Donors with Δ > 0",7.1,ink,TRUE,rot=90)
      yield_facet(1);yield_facet(2)
      seg(254.6,359,254.6,476,line,.72)
    }

    main_plate <- function(){
      new_page();heat_panel()
      stripe(190.8);ridge_panel();joint_panel()
      seg(254.6,206,254.6,333,line,.72);stripe(337.8);yield_panel()
    }

    # 8. Supplementary Figure S3
    # Selection is a cross-sectional comparison of two disjoint donor groups.
    selection_panel <- function(){
      headp(7,9,"a","Selection of paired donors")
      lab(8,23,"Paired (113) versus other eligible donors (265)",7.28,grey,FALSE,"left")
      lab(82,36,"Mean",7,ink,TRUE);lab(181,36,"Standardized difference",6.95,ink,TRUE)
      # The first two columns give unstandardized summaries for all groups.
      xx <- c(132,164.5,197,229.5)
      lab(8,47,"Variable",7.1,grey,TRUE,"left")
      lab(65,47,"Paired",6.86,grey,TRUE);lab(99,47,"Other",6.86,grey,TRUE)
      for(i in 1:4)lab(xx[i],47,c("All",grp)[i],7,c(ink,colours)[i],TRUE)
      yy <- 59+(0:5)*13.55
      for(j in 1:6){
        y <- yy[j]; tr <- elig[elig$variable==vars[j],]; tr <- tr[match(c("All",grp),tr$stratum),]
        if(j%%2==1)rect(7,y-6.4,107.5,12.8,faint)
        lab(8,y,c("Age, y","Male, %","PMI, h","Nuclei","Depth, k","Batches")[j],7.01,ink,FALSE,"left")
        ad <- c(1,100,1,1,.001,1)[j]
        for(k in 1:2)lab(c(65,99)[k],y,fmt(c(tr$mean_in[1],tr$mean_out[1])[k]*ad,c(1,1,2,0,0,2)[j]),7.04,ink)
        for(i in 1:4){
           v <- tr$SMD[i]
           cl <- if(v<0)tint(blue,min(1,abs(v)/1.4)) else tint(teal,min(1,abs(v)/1.4))
           rect(xx[i]-15.9,y-6.4,31.8,12.8,cl)
           lab(xx[i],y,fmt(v,2,TRUE),7.04,if(v>.83 ||v< -.78)white else ink,i==1)
        }
      }
      lab(8,143,"−1.4",6.86,blue,TRUE,"left")
      grade(27,139.6,74,6.8,c(sapply(seq(1,0,length.out=42),function(k)tint(blue,k)),sapply(seq(0,1,length.out=42),function(k)tint(teal,k))))
      lab(64,143,"0",6.3,ink,TRUE)
      lab(105,143,"+1.4",6.86,dark,TRUE,"left")
      lab(245,143,"Depth in thousands",6.8,grey,FALSE,"right")
    }
    upset_panel <- function(){
      headp(260,9,"b","Donor overlap after state reassignment")
      lab(261,23,"Two-state classification with donors held out",7.2,grey,FALSE,"left")
      for(i in 1:3){
        x <- c(268,333,403)[i]
        rect(x-2.8,34,5.65,5.65,colours[i])
        lab(x+5.3,36.7,grp[i],7,colours[i],TRUE,"left")
      }
      # Exact disjoint intersections: published only, both, reassigned only.
      ns <- as.matrix(sel[match(grp,sel$diagnosis),c("lost","kept","gained")])
      xx <- c(370,421,472);yy <- 106
      for(u in c(0,20,40,60)){
        y <- yy-u*.864; seg(345,y,496,y,line,.61)
        lab(339,y,u,6.7,grey,FALSE,"right")
      }
      txt(327,80,"Donors",7.2,grey,TRUE,rot=90)
      for(i in 1:3){
        y <- yy
        for(j in 1:3)if(ns[j,i]){
          h <- ns[j,i]*.864
          rect(xx[i]-14,y-h,28,h,colours[j])
          if(h>7.25)lab(xx[i],y-h/2,ns[j,i],6.73,white,TRUE)
          y <- y-h
        }
        lab(xx[i],y-5.4,sum(ns[,i]),7.48,ink,TRUE)
      }
      for(j in 1:2){
        y <- c(120,135)[j]
        if(j==1)rect(260,y-6.5,239,13,faint)
        lab(264,y,c("Published","Reassigned")[j],7.18,ink,TRUE,"left")
        lab(332,y,sum(sel[[c("orig","oof")[j]]]),7.35,grey,TRUE,"right")
        dot(xx,y,2.83,"#D2DEE5")
      }
      seg(xx[2],120,xx[2],135,ink,1.55)
      dot(xx[1:2],120,3.04,ink); dot(xx[2:3],135,3.04,ink)
    }
    # A ribbon spans classification schemes, not time. Width = n donors.
    sign_panel <- function(){
      headp(7,163,"c","Direction after two-state reassignment")
      lab(8,176,"52 shared donors",7.06,grey,TRUE,"left")
      cc <- c(teal,rust,"#BF8E24",blue)
      for(j in 1:4){
         x <- c(92,132,172,212)[j]
         rect(x,173,5.8,5.8,cc[j])
         lab(x+9,176,c("+ to +","+ to −","− to +","− to −")[j],6.9,grey,TRUE,"left")
      }
      for(i in 1:2){
        gn <- genes[i]; z <- re[re$gene==gn,]
        cx <- c(65,189)[i];l <- cx-34; r <- cx+34
        gene_lab(cx,190,gn,8.13,"centre")
        lab(l,201,"Published",6.8,grey,TRUE); lab(r,201,"Reassigned",6.8,grey,TRUE)
        N <- c(z$both_positive,z$original_positive_only,z$reassigned_positive_only,z$both_negative)
        ha <- N*1.19
        left <- c(0,ha[1],ha[1]+ha[2]+5,sum(ha[1:3])+5)+209
        right <- c(0,ha[1]+ha[3]+5,ha[1],sum(ha[1:3])+5)+209
        t <- seq(0,1,length.out=75);x <- l+3+t*(r-l-6)
        for(k in c(1,4,3,2)){
          y <- left[k]+(right[k]-left[k])*(3*t^2-2*t^3)
          poly(c(x,rev(x)),c(y,rev(y+ha[k])),alpha(cc[k],.57),white,.32)
        }
        for(j in 1:2){
          n <- c(z$published_positive,z$remap_positive)[j];x <- c(l,r)[j]
          rect(x-3.1,209,6.2,n*1.19,teal)
          rect(x-3.1,214+n*1.19,6.2,(52-n)*1.19,blue)
          gv <- if(j==1)"right" else "left"
          lab(x+(-1)^j*5.5,209+n*1.19/2,paste0(n," (+)"),6.98,dark,TRUE,gv)
          lab(x+(-1)^j*5.5,214+1.19*(n+52)/2,paste0(52-n," (−)"),6.98,blue,TRUE,gv)
        }
        for(k in 1:4) {
          x <- cx-42+26.4*(k-1);rect(x-3.2,282.5,5.4,5.4,cc[k])
          lab(x+5.6,285.3,N[k],7.05,ink,TRUE,"left")
        }
        lab(cx,298,paste0(z$same_sign," / 52 retained the same sign"),7.06,gene_cl(gn),TRUE)
        lab(cx,310,paste0("Median Δ   ",fmt(z$published_common_median,3,TRUE),"  →  ",fmt(z$remap_median,3,TRUE)),6.96,ink)
      }
    }
    paired_panel <- function(){
      headp(260,163,"d","Paired NAMPT expression by ROSMAP group")
      for(i in 1:2) {
         x <- c(288,392)[i];cl <- c(rust,blue)[i]
         seg(x,176,x+13,176,cl,1.58)
         lab(x+17,176,c("MG2 higher","MG0 higher")[i],7.13,cl,TRUE,"left")
      }
      Y <- scaler(c(3,10),c(277,204))
      for(v in c(3,5,7,9)){
        seg(282,Y(v),501,Y(v),line,.61)
        lab(278,Y(v),v,6.86,grey,FALSE,"right")
      }
      txt(266,240.5,"NAMPT (log₂ CPM)",7.2,ink,TRUE,rot=90)
      for(i in 1:3) {
         cx <- c(319,392,465)[i];x1 <- cx-16;x2 <- cx+16
         z <- d[d$group==grp[i],]
         a <- ref[ref$stratum==grp[i],]
         lab(cx,190,paste0(grp[i],"  (",nrow(z),")"),7.53,colours[i],TRUE)
         lab(x1,199.3,"MG0",6.91,grey,TRUE);lab(x2,199.3,"MG2",6.91,grey,TRUE)
         for(k in 1:2){
           v <- if(k==1)z$log0 else z$log2
           f <- kde(v);x <- c(x1-3,x2+3)[k]; y <- Y(f$value)
           dxk <- x+(-1)^k*11.7*f$height
           poly(c(dxk,rep(x,length(y))),c(y,rev(y)),tint(colours[i],.30))
           path(dxk,y,colours[i],.92)
         }
         for(j in order(-z$delta)){
           cl <- if(z$delta[j]>0)rust else blue
           seg(x1,Y(z$log0[j]),x2,Y(z$log2[j]),alpha(cl,.41),.81)
           dot(c(x1,x2),Y(c(z$log0[j],z$log2[j])),1.29,alpha(cl,.83),white,.28)
         }
         lab(cx,287,paste0(a$positive,"/",a$n,"  MG2 higher"),7.05,ink,TRUE)
         lab(cx,300,paste0("Median Δ  ",fmt(a$median,3,TRUE)),7.32,rust,TRUE)
      }
      lab(390,311.4,"Δ = MG2 − MG0 within each donor (log₂ CPM)",6.92,grey)
    }
    # Two distinct estimands. Paired group coefficient vs. change in mixture.
    effect_panel <- function(){
      headp(7,331,"e","Adjusted group differences in paired expression")
      lab(8,345,"lateAD − nonAD in mean Δ (log₂ CPM)",7.08,grey,FALSE,"left")
      dot(148,345,2.02,white,ink,1);lab(153,345,"HC3",6.83,grey,FALSE,"left")
      diamond(183,345,2.5,ink);lab(189,345,"Bootstrap",6.83,grey,FALSE,"left")
      X <- scaler(c(-.9,.35),c(53,243))
      for(v in c(-.8,-.6,-.4,-.2,0,.2)){
        seg(X(v),358,X(v),409,if(v==0)ink else line,if(v==0).97 else .65,if(v==0)2 else 1)
        lab(X(v),415,if(v==0)"0" else fmt(v,1),6.87)
      }
      for(i in 1:2){
        z <- dx[i,];gh <- b[i,];gn <- genes[i];cl <- gene_cl(gn)
        y <- c(369,397)[i];gene_lab(8,y,gn,7.52)
        whisk(X(z$lo),X(z$hi),y-4.7,cl,2.6,1.07)
        dot(X(z$beta),y-4.7,2.43,white,cl,1.08)
        rect(X(gh$lo),y+1.1,X(gh$hi)-X(gh$lo),7.2,tint(cl,.26))
        seg(X(gh$paired_loo_min),y+4.7,X(gh$paired_loo_max),y+4.7,cl,2.34)
        diamond(X(z$beta),y+4.7,3.48,cl,white,.56)
      }
      lab(8,430,"Estimate",7.06,grey,TRUE,"left")
      lab(95,430,"HC3 95% CI",7.06,grey,TRUE)
      lab(194,430,"Bootstrap 95% CI",7.06,grey,TRUE)
      for(i in 1:2){
        y <- 431+12.6*i;gh <- b[i,];z <- dx[i,];cl <- gene_cl(genes[i])
        if(i==1)rect(7,y-6,240,12,faint)
        lab(23,y,fmt(z$beta,3,TRUE),7.33,cl,TRUE)
        lab(95,y,rng(z$lo,z$hi),7.11,ink)
        lab(194,y,rng(gh$lo,gh$hi),7.11,ink)
      }
      seg(8,471,22,471,ink,2.34)
      lab(27,471,"Range of estimates after omitting one donor at a time",6.93,grey,FALSE,"left")
    }
    mixture_panel <- function(){
      headp(260,331,"f","Sensitivity to the MG2 proportion")
      lab(261,345,paste0("Two-state mixture with MG2 fixed at ",fmt(100*target,1),"%"),7.26,grey,FALSE,"left")
      xs <- scaler(c(-.265,0),c(314,457))
      lab(261,358,"Gene",6.96,grey,TRUE,"left");lab(390,358,"lateAD − nonAD (log₂ CPM)",7.0,grey,TRUE)
      seg(xs(0),365,xs(0),407,ink,.91,2)
      for(i in 1:2){
        z <- mix[i,];cl <- gene_cl(genes[i]);y <- c(374.5,397.5)[i]
        gene_lab(261,y,genes[i],7.48)
        x0 <- xs(z$Observed_share);x1 <- xs(z$Fixed_nonAD)
        rect(x0,y-7.6,xs(0)-x0,6.6,tint(cl,.29))
        rect(x1,y+1,xs(0)-x1,6.6,cl)
        lab(x0-4,y-4.3,fmt(z$Observed_share),6.95,ink,FALSE,"right")
        lab(x1-4,y+4.3,fmt(z$Fixed_nonAD),7.02,cl,TRUE,"right")
      }
      lab(462,370.2,"Observed",6.98,ink,FALSE,"left");lab(462,378.8,"Fixed",6.98,ink,TRUE,"left")
      lab(462,393.2,"Observed",6.98,ink,FALSE,"left");lab(462,401.8,"Fixed",6.98,ink,TRUE,"left")
      seg(261,414,501,414,line,.74)
      lab(261,429,"Fixed − observed",7.06,grey,TRUE,"left")
      lab(376,429,"Shift",7.06,grey,TRUE);lab(456,429,"Bootstrap 95% CI",7.06,grey,TRUE)
      for(i in 1:2){
        z <- mix[i,];cl <- gene_cl(genes[i]);y <- 431+12.6*i
        if(i==1)rect(260,y-6,241,12,faint)
        gene_lab(262,y,genes[i],7.11)
        lab(376,y,fmt(z$Fixed_minus_observed,3,TRUE),7.21,cl,TRUE)
        lab(456,y,rng(z$lo,z$hi),7.11,ink)
      }
      lab(261,471,"Both analyses used 5,000 stratified donor resamples.",6.98,grey,FALSE,"left")
    }
    supp_plate <- function(){
      new_page();selection_panel();upset_panel()
      seg(253.6,17,253.6,146,line,.73);stripe(152.6)
      sign_panel();paired_panel();seg(253.6,170,253.6,312,line,.73)
      stripe(320.4);effect_panel();mixture_panel()
      seg(253.6,339,253.6,474,line,.73)
    }

    # Export the same ten vector panels separately. A small perimeter is left
    # for publication layout. No data are rasterized in these PDF files.
    detail_pdf <- function(code,fun,x0,y0,x1,y1){
      fn <- file.path(out,"Panels",paste0("Figure",code,"_v2.pdf"))
      cairo_pdf(fn,width=(x1-x0)/72,height=(y1-y0)/72,family=face,bg="white",fallback_resolution=600)
      on.exit(dev.off(),add=TRUE)
      grid.newpage()
      pushViewport(viewport(x=ux(-x0),y=unit(1,"npc")+ux(y0),width=ux(W),height=ux(main_h),
          just=c("left","top"),clip="off"))
      fun()
      popViewport()
    }
    dir.create(file.path(out,"Panels"),showWarnings=FALSE)
    detail_pdf("3a",heat_panel,0,0,511,191)
    detail_pdf("3b",ridge_panel,0,191,254,338)
    detail_pdf("3c",joint_panel,255,191,511,338)
    detail_pdf("3d",yield_panel,0,338,511,482)
    detail_pdf("S3a",selection_panel,0,0,253,153)
    detail_pdf("S3b",upset_panel,254,0,511,153)
    detail_pdf("S3c",sign_panel,0,153,253,320)
    detail_pdf("S3d",paired_panel,254,153,511,320)
    detail_pdf("S3e",effect_panel,0,320,253,482)
    detail_pdf("S3f",mixture_panel,254,320,511,482)
    ff <- list.files(file.path(out,"Panels"),full.names=TRUE)
    verify("Ten panel PDFs",length(ff)==10 && all(file.size(ff)>1000))

    # Separate, machine-linked numerical key. These are author-side pages.
    companion <- function() {
      cairo_pdf(file.path(out,"Audit","Result3_Numerical_Key_v2.pdf"),width=W/72,height=main_h/72,
                family=face,bg="white",onefile=TRUE)
      on.exit(dev.off(),add=TRUE)
      new_page()
      txt(8,16,"Figure 3   /   Direction, magnitude and multiplicity",12.3,ink,TRUE,"left")
      txt(501,16,"1  /  2",8,teal,TRUE,"right")
      txt(8,32,"Each test uses the non-tied pairs among 113 donors. Positive differences indicate higher expression in MG2.",7.7,grey,FALSE,"left")
      X <- c(12,62,86,108,158,230,292,352,414,473)
      h <- c("Gene","Pos.","Neg.","Ties","% +   [95% CI]","Median Δ","IQR","Exact P","BH 18","BH 50")
      for(k in 1:2){
        z <- if(k==1)met else sm[order(-sm$median),]
        y <- if(k==1)51 else 220
        txt(8,y,if(k==1)"Metabolic genes in order of absolute median difference" else "Other eligible genes in panel order",8.55,dark,TRUE,"left")
        rect(8,y+8,494,14,ink)
        for(j in seq_along(X))txt(X[j],y+15,h[j],6.85,white,TRUE,if(j==1)"left" else "centre")
        for(i in 1:nrow(z)){
          a <- z[i,]; yy <- y+31+(i-1)*15.6
          if(i%%2==1)rect(8,yy-7.6,494,15.2,faint)
          if(a$gene=="NAMPT")rect(8,yy-7.6,494,15.2,tint(rust,.10))
          v <- c(a$gene,a$positive,a$negative,a$ties,sprintf("%.1f [%.1f, %.1f]",a$fraction*100,a$lower*100,a$upper*100),
                 fmt(a$median,3,TRUE),rng(a$Q1,a$Q3),expo(a$exact),expo(a$BH18),expo(a$BH50))
          for(j in seq_along(X)){
            cl <- if(j==1 && a$gene=="NAMPT")rust else if((j==9 && a$BH18<.05)||(j==10 && a$BH50<.05))dark else ink
            txt(X[j],yy,v[j],if(j==5||j==7)6.66 else 7.01,cl,cl!=ink || j==1,if(j==1)"left" else "centre",j==1)
          }
        }
      }
      seg(8,405,502,405,line)
      txt(8,418,"Δ = inflammatory I (MG2) minus homeostatic (MG0) expression in log₂ counts per million. IQR = 25th to 75th percentiles.",7.43,grey,FALSE,"left")
      txt(8,432,"Exact binomial intervals describe the positive fraction. Two-sided sign tests omit one tie for LAMP1.",7.43,grey,FALSE,"left")
      txt(8,446,"BH 18 uses eligible genes. BH 50 includes 32 untested genes at P = 1 for adjustment only.",7.43,grey,FALSE,"left")
      txt(8,462,"All reported values are rounded after calculation. The 18 unrounded records are in Figure3a_all18.csv.",7.56,dark,TRUE,"left")
      new_page()
      txt(8,16,"Figure S3d   /   Paired NAMPT expression",12.3,ink,TRUE,"left")
      txt(501,16,"2  /  2",8,teal,TRUE,"right")
      txt(8,32,"Donors are grouped by ROSMAP category, then by increasing Δ. Identifiers are study codes. Values are in log₂ CPM.",7.7,grey,FALSE,"left")
      t <- d[order(match(d$group,grp),d$delta),]
      for(j in 0:2){
        x <- 8+167*j;xx <- x+c(6,50,90,123,157)
        rect(x,44,160,13,ink)
        for(i in 1:5)txt(xx[i],50.5,c("ID","Group","MG0","MG2","Δ")[i],6.85,white,TRUE,c("left","centre","right","right","right")[i])
        for(i in 1:38){
          idx <- i+j*38
          if(idx>nrow(t))break
          v <- t[idx,];yy <- 63.2+(i-1)*10.28
          if(i%%2==1)rect(x,yy-5.05,160,10.1,faint)
          rect(x,yy-4.4,2.65,8.8,gcolors[v$group])
          vv <- c(v$id,v$group,fmt(v$log0),fmt(v$log2),fmt(v$delta,3,TRUE))
          for(m in 1:5)txt(xx[m],yy,vv[m],6.82,if(m==5)if(v$delta>0)rust else blue else ink,m==5,
                 c("left","centre","right","right","right")[m])
        }
      }
      seg(8,455,502,455,line)
      txt(8,467,"Calculated before rounding. Full precision, TMM factors and counts are provided in FigureS3d_paired_NAMPT.csv.",7.4,grey,FALSE,"left")
    }
    companion()



    # 9. Save all formats from the very same drawing functions. Files are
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
    for (format_id in c("pdf","svg","png","tiff")) {
      message("Writing ",format_id)
      render("Figure3_v2",format_id,main_plate,main_h)
      render("FigureS3_v2",format_id,supp_plate,supp_h)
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
    print_spec <- data.frame(figure=c("Figure 3","Figure S3"),width_mm=width_mm,height_mm=height_mm,
       aspect_ratio="18:17",width_300=round(width_mm*300/25.4),height_300=round(height_mm*300/25.4),
       width_600=round(width_mm*600/25.4),height_600=round(height_mm*600/25.4))
    write_audit(print_spec,"Print_dimensions.csv")
    write_audit(checks,"Checks.csv")
    write_audit(data.frame(file=basename(figs),bytes=file.size(figs),
                           md5=unname(tools::md5sum(figs))),"Rendered_files.csv")
    writeLines(c("AD9 / Result 3 v2 / Stage 4.9 and matched Sun PFC counts",
          paste("Requested font:",face), "Nominal size 180 by 170 mm for both figures. PDF uses integer points.",
          "All 18 paired transcripts rebuilt. Sign tests verified. Archived resampling summaries and equal-yield draws.",
          capture.output(sessionInfo())),file.path(out,"Audit","Session.txt"))
    message("Passed: ",nrow(checks)," checks. Output: ",normalizePath(out,winslash="/"))
    invisible(out)
  }
  main()
})
