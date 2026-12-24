# AD9  |  R source only  |  R04
# Local input directory: AD9_Result4_v1/Inputs/ under AD9_ROOT (default E:/AD9/).
# Source archive: AD9_Result4_v1.zip
# Archive SHA-256: f20a9ff0a7eb7d7376ba27c2f1e3ace1b87ecd2dd7d154ba249cfdee6c98ae61
# Original R SHA-256: cd9a7f988c4f26b23e85fdff01b0fe71a6c0607da83d86a419ffb248637d74c2
# Input files are external. Retain the complete, unmodified Inputs directory.
# ==============================================================================
# AD9  |  Result 4  |  Figure 4 and Supplementary Figure S4
# Stage 4.9 sections 3.4 and 3.5. ROSMAP and SEA-AD records stay separate.
# Refit 36 group comparisons, check archived sensitivities and render the plots.
# Windows: save this script under E:/AD9/ and run in RStudio:
# source("E:/AD9/AD9_Result4_v1.R", encoding = "UTF-8")
# All 18 genes are reconstructed from paired pseudobulk counts with frozen TMM factors.
# See the full package for source details. Run in a UTF-8 R session.
# ==============================================================================
local({
  main <- function() {
    suppressPackageStartupMessages(library(grid))
    suppressPackageStartupMessages(library(stats))
    # AD9_ROOT is optional for portable execution. The requested default is E:/AD9/.
    root <- Sys.getenv("AD9_ROOT", unset = "E:/AD9/")
    if (!dir.exists(root)) dir.create(root,recursive=TRUE,showWarnings=FALSE)
    if (!dir.exists(root)) stop("Cannot access root directory: ",root)
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    wd0 <- setwd(root)
    on.exit(setwd(wd0), add = TRUE)
    opt0 <- options(OutDec = ".", stringsAsFactors = FALSE, warn = 1)
    on.exit(options(opt0), add = TRUE)
    project <- file.path(root, "AD9_Result4_v1")
    input <- file.path(project, "Inputs")
  local_index <- file.path(input, "MD5.csv")
  if (!file.exists(local_index)) stop("Missing input index: ", local_index, call.=FALSE)
  if (unname(tools::md5sum(local_index))!="cd593437ef969d78c4a34d841e909db1")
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
    checks <- data.frame(item=character(),status=character(),detail=character())
    verify <- function(item, value, detail="") {
      if (!length(value) || !isTRUE(all(value)))
        stop("Frozen-data audit failed: ",item," (",detail,")")
      checks <<- rbind(checks,data.frame(item=item,status="PASS",detail=detail))
    }
    verify("Input integrity", md==index$md5, "23 input files")

    # 1. Reconstruct all 2,034 donor-by-gene differences from state pseudobulks.
    # PFC TMM factors were estimated on the original full set of 16,228 features.
    near <- function(a,b,tol=1e-9) length(a)==length(b) && length(a)>0 && !anyNA(c(a,b)) && max(abs(a-b))<tol
    grp <- c("nonAD","earlyAD","lateAD")
    genes <- c("NAMPT","KYNU")
    scn <- read_in("Table_S1_Paired_expression.csv")
    dx <- read_in("Table_S8_Paired_diagnosis.csv")
    bands <- read_in("Table_S29_By_group.csv")
    verify("Eligible genes and planned contrasts",nrow(scn)==18 && nrow(dx)==100 &&
      all(table(dx$gene,dx$group)==1L) && all(table(dx$group)==50L) &&
      sum(dx$status=="ESTIMATED")==36 && all((dx$status=="ESTIMATED")== (dx$gene %in% scn$gene)))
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
    verify("18 gene medians and signs",near(apply(D,1,median),scn$median) &&
       near(rowSums(D>0),scn$positive) && near(rowSums(D<0),scn$negative))
    for(g in c("All",grp)) for(gn in genes) {
       z <- D[gn,d$group==g | g=="All"]
       a <- subset(bands,stratum==g & gene==gn)
       verify(paste("S29",gn,g),length(z)==a$n && sum(z>0)==a$positive && sum(z==0)==0 &&
          sum(z<0)==a$negative && near(quantile(z,c(.25,.5,.75)),c(a$Q1,a$median,a$Q3)) &&
          near(binom.test(sum(z>0),length(z))$conf.int,c(a$lower95,a$upper95),1e-8))
    }
    write_audit(data.frame(id=d$id,group=d$group,t(D),row.names=NULL),"Figure4a_donor_differences.csv")
    write_audit(bands,"Figure4a_groups.csv")
    # 2. Refit both contrasts in a single model for each transcript.
    # Z is a full orthonormal basis of the centred nuisance space (age at death,
    # sex, PMI, 13 independent fractions). See Provenance/Prepare_inputs.R.
    Z <- read_in("PFC_adjustment_basis.csv")
    verify("Coded donors",!anyDuplicated(Z$id) && setequal(d$id,Z$id))
    Z <- as.matrix(Z[match(d$id,Z$id),-1L])
    verify("Nuisance space",near(crossprod(Z),diag(16)) && max(abs(colMeans(Z)))<1e-10)
    X <- cbind(constant=1,earlyAD=as.integer(d$group==grp[2]),lateAD=as.integer(d$group==grp[3]),Z)
    Y <- t(D)
    df <- nn-qr(X)$rank
    Q <- qr.Q(qr(X))
    h <- rowSums(Q^2)
    deg <- read_in("Table_S65_Design.csv")
    archiveX <- subset(deg,model=="MIN20_all_batch")
    verify("Full rank design and leverage",df==94 && df==archiveX$df && ncol(X)==19 &&
         near(max(h),archiveX$max_hat) && max(h)<1 && near(sum(h),19))
    A <- solve(crossprod(X),t(X))
    beta <- A %*% Y
    errors <- Y - X%*%beta
    VV <- list()
    fits <- do.call(rbind,lapply(scn$gene,function(gn) {
      # HC3 sandwich. For OLS, each column below is the full coefficient
      # minus the coefficient with one donor removed, by the deletion identity.
      U <- sweep(A[2:3,],2,errors[,gn]/(1-h),"*")
      V <- tcrossprod(U)
      VV[[gn]] <<- V
      b <- beta[2:3,gn]
      s <- sqrt(diag(V))
      data.frame(gene=gn,group=grp[2:3],ref=grp[1],n=nn,df=df,beta=b,se=s,
        lo=b-qt(.975,df)*s,hi=b+qt(.975,df)*s,p=2*pt(-abs(b/s),df),row.names=NULL)
    }))
    fits$q100 <- p.adjust(fits$p,method="BH",n=nrow(dx))
    matchkey <- function(x) paste(x$gene,x$group)
    ref <- dx[match(matchkey(fits),matchkey(dx)),]
    err <- data.frame()
    for(a in c("n","df","beta","se","lo","hi","p","q100")){
       mx <- max(abs(fits[[a]]-ref[[a]]))
       verify(paste("All 36 estimates agree with S8",a),near(fits[[a]],ref[[a]]),sprintf("max |error| = %.3g",mx))
       err <- rbind(err,data.frame(field=a,N=nrow(fits),max_abs_error=mx))
    }
    fam <- subset(read_in("Table_S4_Multiplicity.csv"),family=="Paired gene by AD group")
    verify("S4 BH family",fam$BH_family_size==100 && fam$estimable==nrow(fits) &&
           fam$q_below_0.05==sum(fits$q100<.05) && min(fits$q100)==1 && all(fits$lo<0 & fits$hi>0))
    write_audit(fits,"Figure4b_36_HC3_refits.csv")
    write_audit(err,"HC3_vs_S8.csv")
    # 3. Each ellipse concerns one gene. Axes are the earlyAD and lateAD
    # coefficients against nonAD. Use a 2-df asymptotic Wald region, not the
    # individual univariate t intervals. No new family of significance tests.
    ang <- seq(0,2*pi,length.out=361)
    ell <- do.call(rbind,lapply(genes,function(gn){
      V <- VV[[gn]]
      B <- beta[2:3,gn]
      pts <- sweep(sqrt(qchisq(.95,df=2))*cbind(cos(ang),sin(ang))%*%chol(V),2,B,"+")
      verify(paste("Wald geometry",gn),max(abs(mahalanobis(pts,B,V)-qchisq(.95,2)))<1e-8 &&
             as.numeric(crossprod(B,solve(V,B)))<qchisq(.95,2))
      data.frame(gene=gn,earlyAD=pts[,1],lateAD=pts[,2])
    }))
    write_audit(ell,"Figure4c_Wald_contours.csv")
    write_audit(do.call(rbind,lapply(genes,function(g) data.frame(gene=g,row=grp[-1],VV[[g]],row.names=NULL))),
         "Figure4c_HC3_covariance.csv")
    # 4. Eight previously fitted specifications. All 32 archived intervals
    # are independently checked against their reported coefficient, SE and df.
    spec <- read_in("Table_S31_Batch_and_context.csv")
    order8 <- c("Base","Yield","Pair_batch","Single_batch","No_batch","Inflammatory","Antiviral","Phagocytic")
    verify("S31 model structure",nrow(spec)==32 && setequal(spec$model,order8) &&
          all(table(spec$model,spec$group,spec$term)==1L) && all(spec$vs=="nonAD") &&
          all(spec$n==ifelse(spec$model=="Single_batch",98,ifelse(spec$model=="Pair_batch",112,113))))
    verify("S31 HC3 limits and two-sided P",near(spec$beta-qt(.975,spec$df)*spec$se,spec$lo) &&
          near(spec$beta+qt(.975,spec$df)*spec$se,spec$hi) && near(2*pt(-abs(spec$beta/spec$se),spec$df),spec$p))
    for(gn in genes) verify(paste("S31 base matched",gn),
       near(subset(spec,model=="Base" & term==gn & group=="lateAD")$beta,beta[3,gn]))
    verify("S31 lateAD limits",all(spec$lo[spec$group=="lateAD"]<0 & spec$hi[spec$group=="lateAD"]>0))
    verify("Reduced batch specification",subset(deg,model=="MIN20_pair_batch_unreduced")$saturated==1 &&
      subset(deg,model=="MIN20_pair_batch_reduced")$rows==112 &&
      subset(deg,model=="MIN20_pair_batch_reduced")$saturated==0)
    write_audit(subset(spec,group=="lateAD"),"Figure4d_16_model_estimates.csv")
    # 5. Explicit deletion refits. The sum of squared deletion shifts equals
    # the HC3 variance for the chosen coefficient. Rank donors within each gene.
    boot <- read_in("PFC_paired_bootstrap.csv")
    del <- t(vapply(seq_len(nn),function(i)
       lm.fit(X[-i,,drop=FALSE],Y[-i,genes,drop=FALSE])$coefficients[3,],numeric(2L)))
    colnames(del) <- genes
    impact <- do.call(rbind,lapply(genes,function(gn){
      r <- subset(boot,term==paste0("Delta_",gn))
      v <- del[,gn]
      shift <- v-beta[3,gn]
      verify(paste(gn,"113 direct deletion fits"),r$paired_loo_n==nn &&
         near(range(v),c(r$paired_loo_min,r$paired_loo_max)) &&
         near(shift,-A[3,]*errors[,gn]/(1-h)) && near(sum(shift^2),VV[[gn]][2,2]))
      f <- shift^2/sum(shift^2)
      i <- order(-f,d$id)
      data.frame(gene=gn,rank=seq_along(i),id=d$id[i],group=d$group[i],beta_minus_i=v[i],
          shift=shift[i],variance_fraction=f[i],cumulative=cumsum(f[i]))
    }))
    write_audit(impact,"Figure4e_deletion_influence.csv")
    # Cross references retained in the manuscript for Figure 3d and S3b-c.
    eq <- read_in("PFC_equal_yield.csv")
    marker_overlap <- read_in("Table_S28_Source_marker_overlap.csv")
    remap <- read_in("Table_S30_Held_out_labels.csv")
    keep2 <- read_in("23_oof_selection.csv")
    verify("Eligibility after reassignment",near(colSums(keep2[,2:6]),c(113,57,52,61,5)) &&
           all(keep2$kept+keep2$lost==keep2$orig & keep2$kept+keep2$gained==keep2$oof))
    verify("Equal-yield archive",all(eq$valid==1000) && eq$fraction_gt_zero[eq$gene=="NAMPT"]==1 &&
          eq$fraction_gt_zero[eq$gene=="KYNU"]==.057)
    tx <- subset(marker_overlap,gene%in%genes)
    verify("Marker list checks",nrow(tx)==2 && all(!as.logical(tx$in_MG0_markers) & !as.logical(tx$in_MG2_markers)))
    verify("Two-state reassignment",all(remap$n==52) &&
          with(subset(remap,gene=="NAMPT"),published_positive==47 && remap_positive==42 && same_sign==45))

    # Use ONE donor order for both plotted series. Two separately sorted curves
    # may look similar even if high-contribution donors differ between genes.
    byN <- subset(impact,gene=="NAMPT")
    byK <- subset(impact,gene=="KYNU")
    common <- data.frame(rank=1:nn,id=byN$id,NAMPT=byN$cumulative,
          KYNU=cumsum(byK$variance_fraction[match(byN$id,byK$id)]))
    verify("Variance shares in common donor order",near(unlist(common[nn,genes]),c(1,1)) &&
       all(diff(common$KYNU)>=0) && all(diff(common$NAMPT)>=0))
    write_audit(common,"Figure4e_NAMPT_order.csv")

    # 6. Supplementary Figure S4 follows the existing numbering for section 3.5.
    # Internal donor-held-out classifications are separate from external donors.
    cv <- read_in("Table_S49_Confusion.csv")
    cls <- cv$actual
    C <- as.matrix(cv[,cls])
    rownames(C) <- cls
    acc <- sum(diag(C))/sum(C)
    perf <- read_in("Table_S47_Reference_recovery.csv")
    fold <- read_in("Table_S48_CV_folds.csv")
    verify("S47-S49 pooled confusion counts",length(cls)==12 && identical(perf$label,cls) &&
        near(rowSums(C),perf$n) && near(colSums(C),perf$predicted) &&
        near(diag(C)/colSums(C),perf$precision) && near(diag(C)/rowSums(C),perf$recall) &&
        near(2*diag(C)/(colSums(C)+rowSums(C)),perf$F1))
    verify("5-fold counts",sum(C)==66594 && sum(fold$donors[fold$label=="MG0"])==423 &&
       all(table(fold$fold,fold$label)==1) && near(tapply(fold$n,fold$label,sum)[cls],rowSums(C)) &&
       near(tapply(fold$predicted,fold$label,sum)[cls],colSums(C)) &&
       near(tapply(fold$recall*fold$n,fold$label,sum)[cls],diag(C),1e-7))
    cm <- C+t(C)
    diag(cm) <- 0
    ij <- which(upper.tri(C),arr.ind=TRUE)
    edges <- data.frame(state1=cls[ij[,1]],state2=cls[ij[,2]],one_to_two=C[ij],
                        two_to_one=t(C)[ij],errors=cm[ij])
    edges <- edges[order(-edges$errors),]
    verify("Chord weights include every error once",sum(edges$errors)==sum(C)-sum(diag(C)))
    write_audit(edges,"FigureS4a_errors.csv")
    write_audit(perf,"FigureS4b_pooled_performance.csv")
    # 7. Eligibility at integer thresholds. Assignment is held fixed. The
    # three threshold choices 10, 20 and 50 are also checked against S43.
    elig <- read_in("SEA_DFC_yield.csv")
    flow <- read_in("Table_S43_Flow.csv")
    verify("DFC threshold and exclusions",nrow(elig)==80 && !anyDuplicated(elig$id) &&
        all((pmin(elig$n0,elig$n2)>=20)==elig$eligible) && sum(elig$eligible)==34)
    for(t in c(10,20,50)) {
       v <- subset(flow,analysis==paste0("DFC_",t))
       ok <- pmin(elig$n0,elig$n2)>=t
       verify(paste("S43 threshold",t),near(tapply(ok,elig$adnc,sum)[v$group],v$Npass) &&
              near(table(elig$adnc)[v$group],v$N))
    }
    adg <- c("Lower","Intermediate","High")
    elig$stratum <- ifelse(elig$adnc%in%c("Not AD","Low"),adg[1],elig$adnc)
    sel <- do.call(rbind,lapply(c(adg,"All"),function(g){
       u <- subset(elig,stratum==g | g=="All")
       N <- vapply(0:100,function(t) sum(pmin(u$n0,u$n2)>=t),integer(1))
       data.frame(group=g,threshold=0:100,eligible=N,total=nrow(u),percent=100*N/nrow(u))
    }))
    verify("DFC groups at 20 nuclei",near(subset(sel,threshold==20)$eligible,c(10,3,21,34)))
    write_audit(sel,"FigureS4c_thresholds.csv")
    sea <- read_in("SEA_paired.csv")
    mh <- read_in("Table_S45_Heldout_module_summary.csv")
    for(an in c("DFC_20","MTG_20")) {
       q <- subset(sea,analysis==an)
       m <- subset(mh,analysis==an)
       le <- c(q$lib0*q$nf0,q$lib2*q$nf2)
       pc <- 2*le/mean(le)
       logc <- log2((c(q$count0,q$count2)+pc)*1e6/(le+2*pc))
       ix <- seq_len(nrow(q))
       verify(paste(an,"NAMPT reconstitution"),near(logc[nrow(q)+ix]-logc[ix],q$delta) &&
          all(q$n0>=20 & q$n2>=20) && !anyDuplicated(q$id))
       verify(paste(an,"marker sets"),m$n==nrow(q) && m$genes0==18 && m$genes2==36 &&
           m$both==sum(q$held_MG0<0 & q$held_MG2>0) && near(colMeans(q[,c("held_MG0","held_MG2")]),c(m$d0,m$d2)))
    }
    front <- subset(sea,analysis=="DFC_20")
    temporal <- subset(sea,analysis=="MTG_20")
    fidx <- match(front$id,elig$id)
    verify("DFC donor crosswalk",setequal(elig$id[elig$eligible],front$id) &&
       near(elig$n0[fidx],front$n0) && near(elig$n2[fidx],front$n2) &&
       all(front$held_MG0<0 & front$held_MG2>0))
    share <- merge(front[c("id","delta")],temporal[c("id","delta")],by="id",suffixes=c("_DFC","_MTG"))
    colnames(share) <- c("id","DFC","MTG")
    ov <- subset(read_in("Table_S54_Overlap.csv"),comparison=="DFC and MTG")
    share <- share[order(share$DFC),]
    share$rank_DFC <- seq_len(nrow(share))
    rho <- cor(share$DFC,share$MTG,method="spearman")
    verify("S54 shared donors and directions",nrow(share)==ov$nBoth && ov$nUnion==length(union(front$id,temporal$id)) &&
       nrow(front)==ov$n1 && nrow(temporal)==ov$n2 && near(ov$spearman,rho) &&
       with(share,sum(DFC>0 & MTG>0)==ov$bothPositive && sum(DFC<0 & MTG<0)==ov$bothNegative &&
                  sum(DFC>0 & MTG<0)==ov$posOnly1 && sum(DFC<0 & MTG>0)==ov$posOnly2))
    write_audit(front[,c("id","held_MG0","held_MG2")],"FigureS4d_marker_scores.csv")
    write_audit(share,"FigureS4e_regions.csv")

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
    accent <- c(NAMPT=rust,KYNU=teal)
    pct <- function(p,dp=1) paste0(fmt(100*p,dp),"%")
    labgene <- function(x,y,gn,size=7.2,just="left") {
        marked <- gn%in%genes
        txt(x,y,gn,size,if(marked) accent[gn] else ink,marked,just,italic=TRUE)
    }
    step_line <- function(x,y,col,lw=1.2,lt=1) {
      grid.lines(ux(rep(x,each=2)[-1]),uy(rep(y,each=2)[-(2*length(y))]),
         gp=gpar(col=col,lwd=lw,lty=lt,lineend="butt",linejoin="round"))
    }
    # The horizontal coordinate is fixed at the observation. Only the
    # perpendicular coordinate changes to separate points. No random jitter.
    swarm <- function(x,spacing) {
       y <- rep(NA_real_,length(x))
       for (j in order(x)) {
          nearj <- which(is.finite(y) & abs(x-x[j])<spacing)
          if (!length(nearj)) { y[j]<-0; next }
          dx <- x[j]-x[nearj]
          dy <- sqrt(pmax(0,spacing^2-dx^2))
          cand <- c(0,y[nearj]+dy,y[nearj]-dy)
          cand <- cand[order(abs(cand))]
          for (v in cand) if(all((v-y[nearj])^2 + dx^2 >= spacing^2-1e-8)) {
             y[j] <- v
             break
          }
       }
       stopifnot(all(is.finite(y)))
       y-mean(range(y))
    }
    panel_a <- function() {
      headp(7,9,"a","Within-donor expression by ROSMAP group")
      dot(226,9,1.8,blue)
      txt(231,9,"One donor",6.95,grey,FALSE,"left")
      seg(278,9,294,9,ink,2.1);diamond(286,9,2.7,ink,white,.55)
      txt(298,9,"Median and IQR",6.95,grey,FALSE,"left")
      txt(503,9,"Δ = MG2 − MG0 (log₂ CPM)",7.15,ink,TRUE,"right")
      yy <- c(41,69,97)
      txt(7,23,"Group",7.1,grey,TRUE,"left")
      for(i in 1:3) {
         txt(7,yy[i],grp[i],7.6,colours[i],TRUE,"left")
         txt(7,yy[i]+9,paste0("n = ",sum(d$group==grp[i])),6.8,grey,FALSE,"left")
      }
      for(k in 1:2) {
         gn <- genes[k]
         x0 <- c(45,290)[k]
         x1 <- c(216,426.8)[k]
         xlim <- list(c(-1.35,3.65),c(-2.48,1.52))[[k]]
         xx <- scaler(xlim,c(x0,x1))
         xm <- c(235,447)[k]; xp <- c(268,485)[k]
         labgene((x0+x1)/2,23,gn,8.2,"centre")
         txt(xm,23,"Median",6.7,grey,TRUE)
         txt(xp,23,"Δ > 0",6.7,grey,TRUE)
         for(t in ceiling(xlim[1]):floor(xlim[2])){
            seg(xx(t),30,xx(t),112,if(t==0) grey else line,if(t==0) .92 else .55,if(t==0) "42" else 1)
            txt(xx(t),119,fmt(t,0),6.8,grey)
         }
         seg(x0,112,x1,112,grey,.65)
         for(i in 1:3) {
            r <- subset(bands,stratum==grp[i] & gene==gn)
            v <- D[gn,d$group==grp[i]]
            x <- xx(v); sp <- 2.54
            offsets <- swarm(x,sp)
            stopifnot(max(abs(offsets))<8.4)
            dot(x,yy[i]-1+offsets,sp*.494,colours[i],white,.2)
            seg(xx(r$Q1),yy[i]+10.8,xx(r$Q3),yy[i]+10.8,ink,2.0)
            diamond(xx(r$median),yy[i]+10.8,2.65,ink,white,.55)
            txt(xm,yy[i]+3,fmt(r$median,3,TRUE),7.45,accent[gn],TRUE)
            txt(xp,yy[i]-.7,paste0(r$positive,"/",r$n),7.45,ink,TRUE)
            txt(xp,yy[i]+8.5,pct(r$positive/r$n),6.95,colours[i])
         }
         txt((x0+x1)*.5,129,"Paired Δ (log₂ CPM)",6.85,ink,TRUE)
      }
      seg(284.5,17,284.5,132,line,.7)
    }
    panel_b <- function() {
       headp(7,147,"b","Group contrasts across 18 genes")
       dot(11,159,2.2,teal)
       txt(16,159,"earlyAD",6.9,teal,TRUE,"left")
       diamond(55,159,2.7,violet)
       txt(60,159,"lateAD",6.9,violet,TRUE,"left")
       txt(214,159,"Reference group  nonAD",6.9,grey,FALSE,"right")
       late <- subset(fits,group=="lateAD")
       late <- late[order(late$beta),]
       early <- subset(fits,group=="earlyAD")
       early <- early[match(late$gene,early$gene),]
       xx <- scaler(c(-.4,.22),c(53,213))
       yy <- seq(170.8,300.4,length.out=18)
       for(i in which(late$gene%in%genes)) rect(6,yy[i]-3.75,209,7.5,tint(accent[late$gene[i]],.095))
       for(v in seq(-.4,.21,.1)) {
          seg(xx(v),166.5,xx(v),305,if(abs(v)<.01) ink else line,.73,if(abs(v)<.01)"43" else 1)
          txt(xx(v),311,if(abs(v)<.01) "0" else fmt(v,1),6.65,grey)
       }
       for(i in seq_len(18)) {
          gn <- late$gene[i]
          labgene(8,yy[i],gn,6.95)
          u <- xx(early$beta[i]);v <- xx(late$beta[i])
          # Slight vertical separation keeps near-coincident group estimates legible.
          k <- if(abs(u-v)<5) 1.45 else 0
          seg(u,yy[i]-k,v,yy[i]+k,"#97AEBB",1.35)
          dot(u,yy[i]-k,2.16,teal,white,.51)
          diamond(v,yy[i]+k,2.63,violet,white,.51)
       }
       txt(7,322,"Adjusted difference in mean Δ (log₂ CPM)",6.75,ink,TRUE,"left")
       txt(215,322,"0/36 at q < .05",6.8,teal,TRUE,"right")
    }
    panel_c <- function(){
       headp(227,147,"c","Joint uncertainty in both group contrasts")
       txt(227,159,"Approximate 95% HC3 Wald regions",7,grey,FALSE,"left")
       txt(502,159,"Both contrasts vs nonAD",7,grey,FALSE,"right")
       xx <- scaler(c(-1.02,.52),c(256,390))
       yy <- scaler(c(-1.02,.52),c(302,168))
       for(v in seq(-1,.5,.5)) {
          vlab <- if(v==0)"0" else fmt(v,1)
          seg(xx(v),168,xx(v),302,if(v==0) grey else line,.75,if(v==0) "43" else 1)
          seg(256,yy(v),390,yy(v),if(v==0) grey else line,.75,if(v==0) "43" else 1)
          txt(xx(v),310,vlab,6.8,grey)
          txt(252,yy(v),vlab,6.8,grey,FALSE,"right")
       }
       for(gn in genes) {
          r <- subset(ell,gene==gn)
          poly(xx(r$earlyAD),yy(r$lateAD),alpha(accent[gn],.115),accent[gn],1.26)
       }
       for(i in 1:2){
          gn <- genes[i]
          v <- beta[2:3,gn]
          if(i==1) diamond(xx(v[1]),yy(v[2]),3.85,rust,white,1) else dot(xx(v[1]),yy(v[2]),3.05,teal,white,1)
       }
       dot(xx(0),yy(0),2.65,white,ink,1.25)
       txt(323,322,"earlyAD − nonAD (log₂ CPM)",7,ink,TRUE)
       txt(230,235,"lateAD − nonAD (log₂ CPM)",7,ink,TRUE,rot=90)
       for(k in 1:2){
          y0 <- 174+(k-1)*58
          gn <- genes[k]
          if(k==1) diamond(400,y0,3.1,rust) else dot(400,y0,2.55,teal)
          labgene(406,y0,gn,8)
          for(j in 1:2) {
             g <- grp[j+1]
             v <- subset(fits,gene==gn & group==g)
             y <- y0+12+(j-1)*21
             txt(397,y,g,7.0,grey,TRUE,"left")
             txt(440,y,fmt(v$beta),7.25,ink,TRUE)
             txt(503,y,paste0("P = ",prob(v$p)),6.95,grey,FALSE,"right")
             txt(397,y+9,paste("95% CI",rng(v$lo,v$hi)),6.95,grey,FALSE,"left")
          }
       }
       seg(397,280,503,280,line,.8)
       dot(400,291,2.4,white,ink,1.05)
       txt(406,291,"Both effects equal zero",6.9,ink,FALSE,"left")
       txt(397,305,"CIs are pointwise.",6.9,grey,FALSE,"left")
       txt(397,316,"P values are unadjusted.",6.9,grey,FALSE,"left")
    }
    panel_d <- function(){
       headp(7,341,"d","Sensitivity of the lateAD − nonAD contrast")
       txt(7,354,"Adjusted difference in mean Δ (log₂ CPM)",6.95,grey,FALSE,"left")
       diamond(156,354,2.8,rust);labgene(161,354,"NAMPT",7.1)
       dot(196,354,2.3,teal);labgene(201,354,"KYNU",7.1)
       txt(280,354,"95% HC3 CI",6.8,grey,FALSE,"right")
       x <- seq(47,266,length.out=8)
       yy <- scaler(c(-1,.5),c(428,363))
       for(i in c(1,3,5,7))rect(x[i]-14.7,360,29.4,71,faint)
       for(t in seq(-1,.5,.5)) {
          seg(30,yy(t),281,yy(t),if(t==0)grey else line,if(t==0)1 else .68,if(t==0)"43" else 1)
          txt(26,yy(t),if(t==0)"0" else fmt(t,1),6.7,grey,FALSE,"right")
       }
       rowlab <- c("Base","Add","Paired","Single","Omit","Inflam.","Antiviral","Phago.")
       row2 <- c("model","yield","batch","batch","batch","score","score","score")
       txt(6,456,"n",6.9,grey,TRUE,"left",TRUE)
       labgene(6,465,"NAMPT",6.55)
       labgene(6,474,"KYNU",6.55)
       for(i in seq_len(8)){
          for(k in 1:2){
             gn <- genes[k]
             r <- subset(spec,group=="lateAD" & term==gn & model==order8[i])
             xc <- x[i]+c(-4.3,4.3)[k]
             col <- accent[gn]
             seg(xc,yy(r$lo),xc,yy(r$hi),col,1.55)
             for(bd in c(r$lo,r$hi)) seg(xc-2.6,yy(bd),xc+2.6,yy(bd),col,1.1)
             if(k==1) diamond(xc,yy(r$beta),3.5,col,white,.75) else dot(xc,yy(r$beta),2.75,col,white,.75)
             txt(x[i],456+k*9,fmt(r$beta),6.65,col,TRUE)
          }
          txt(x[i],438,rowlab[i],6.65,ink,TRUE)
          txt(x[i],446,row2[i],6.65,ink,TRUE)
          txt(x[i],456,r$n,6.65,grey)
       }
    }
    panel_e <- function(){
       headp(292,341,"e","Donor contributions to HC3 variance")
       txt(292,354,"lateAD − nonAD",7,grey,FALSE,"left")
       txt(502,354,"113 leave-one-out fits per gene",6.95,grey,FALSE,"right")
       xx <- scaler(c(0,113),c(321,496))
       yy <- scaler(c(0,1),c(431,364))
       for(p in seq(0,1,.25)){
          seg(321,yy(p),496,yy(p),line,.68)
          txt(317,yy(p),round(p*100),6.6,grey,FALSE,"right")
       }
       for(t in c(0,10,30,50,70,90,113)){
          seg(xx(t),364,xx(t),431,if(t==10) grey else line,.65,if(t==10)"33" else 1)
          txt(xx(t),438,t,6.6,grey)
       }
       seg(xx(0),yy(0),xx(113),yy(1),"#8FA6B2",.91,"44")
       seg(433,418,445,418,"#8FA6B2",.91,"44")
       txt(449,418,"Equal shares",6.45,grey,FALSE,"left")
       for(k in 1:2){
          gn <- genes[k]
          z <- subset(impact,gene==gn)
          xx1 <- xx(0:nn); yy1 <- yy(c(0,common[[gn]]))
          grid.lines(ux(xx1),uy(yy1),gp=gpar(lwd=1.62,col=accent[gn],lty=c("solid","43")[k]))
          dot(xx(10),yy(common[[gn]][10]),2.35,accent[gn],white,.7)
       }
       txt(294,397.5,"Cumulative share (%)",6.9,ink,TRUE,rot=90)
       txt(408.5,448,"Donors ranked by NAMPT contribution",6.95,ink,TRUE)
       txt(366,458,"First 10",6.65,grey,TRUE)
       txt(439,458,"Deletion range (log₂ CPM)",6.65,grey,TRUE)
       for(k in 1:2){
          gn <- genes[k]
          z <- subset(impact,gene==gn)
          y <- 458+k*8.5
          seg(299,y,314,y,accent[gn],1.7,c("solid","43")[k])
          labgene(319,y,gn,7.15)
          txt(366,y,pct(common[[gn]][10]),7.1,accent[gn],TRUE)
          txt(439,y,paste(fmt(min(z$beta_minus_i)),"to",fmt(max(z$beta_minus_i))),7.1,ink,TRUE)
       }
    }
    main_plate <- function(){
       new_page()
       panel_a();panel_b();panel_c();panel_d();panel_e()
       stripe(137);stripe(331)
       seg(221,142,221,326,line,.72);seg(286,336,286,476,line,.72)
    }

    # 8. S4a. In the undirected chord diagram every misclassification counts
    # exactly once. The length of its two matching ends is exactly proportional
    # to the sum of the corresponding off-diagonal cells, with equal angular gaps.
    cc <- c(blue,"#6396BC",teal,"#3F98A0","#39627D",violet,"#9E84A9",
            "#44876F","#7EA5AB","#4E70A6","#8175A1","#A75C49")
    err_chord <- function(cx,cy,r){
       m <- nrow(cm)
       gap <- .067
       arcs <- (2*pi-gap*m)*rowSums(cm)/sum(cm)
       start <- -.5*pi + c(0,cumsum(arcs+gap)[1:(m-1)])
       mid <- start+arcs/2
       at <- function(a,rad) cbind(cx+rad*cos(a),cy+rad*sin(a))
       arc <- function(u,v,R) at(seq(u,v,length.out=max(4,ceiling(abs(v-u)*75))),R)
       bez <- function(p,q) {
          u <- seq(0,1,length.out=35)
          ((1-u)^3)%o%p + (3*u*(1-u)^2)%o%(c(cx,cy)+.26*(p-c(cx,cy))) +
           (3*u^2*(1-u))%o%(c(cx,cy)+.26*(q-c(cx,cy))) + (u^3)%o%q
       }
       facepoly <- function(P,cl,edge=NA,lw=.25) poly(P[,1],P[,2],cl,edge,lw)
       A <- B <- matrix(0,m,m)
       for(i in 1:m){
          jj <- ((i-1-seq_len(m-1))%%m)+1
          w <- arcs[i]*cm[i,jj]/sum(cm[i,])
          B[i,jj] <- start[i]+cumsum(w)
          A[i,jj] <- B[i,jj]-w
       }
       stopifnot(near(rowSums(B-A),arcs),near(B-A,t(B-A)))
       for(j in rev(seq_len(nrow(edges)))){
          i1 <- match(edges$state1[j],cls);i2 <- match(edges$state2[j],cls)
          if(cm[i1,i2]==0) next
          p <- arc(A[i1,i2],B[i1,i2],r-1)
          q <- arc(A[i2,i1],B[i2,i1],r-1)
          P <- rbind(p,bez(p[nrow(p),],q[1,]),q,bez(q[nrow(q),],p[1,]))
          cl <- if(i1==1 && i2==2) alpha(blue,.78) else if(i1==1 && i2==3) alpha(teal,.86) else
                if(i1==1)alpha(blue,.28) else if(i1==3 | i2==3)alpha(teal,.30) else alpha(cc[i1],.29)
          facepoly(P,cl)
       }
       for(i in 1:m) facepoly(rbind(arc(start[i],start[i]+arcs[i],r),
                                     arc(start[i]+arcs[i],start[i],r+5.2)),cc[i])
       for(side in c(-1,1)){
          ii <- which(sign(cos(mid))==side)
          ii <- ii[order(sin(mid[ii]))]
          labs <- cy+(r+12)*sin(mid[ii])
          for(t in 2:length(ii)) labs[t] <- max(labs[t],labs[t-1]+8.2)
          labs <- labs-max(0,max(labs)-cy-r-13)
          for(t in seq_along(ii)){
             i <- ii[t]; loc <- at(mid[i],r+6)
             ox <- cx+(r+12)*cos(mid[i])+2*side
             seg(loc[,1],loc[,2],ox-side*1.2,labs[t],cc[i],.76)
             txt(ox,labs[t],cls[i],6.9,if(i%in%c(1,3)) cc[i] else ink,TRUE,if(side==1)"left" else "right")
          }
       }
    }
    supp_a <- function(){
      headp(7,9,"a","Misclassification between microglial states")
      txt(7,22,"ROSMAP",7.2,ink,TRUE,"left")
      txt(48,22,"423 donors across five held-out folds",7,grey,FALSE,"left")
      err_chord(100,113,62.5)
      txt(208,51,"Accuracy",7.15,grey,TRUE)
      txt(208,64,pct(acc),10.2,ink,TRUE)
      txt(208,83,"Errors",7.15,grey,TRUE)
      txt(208,95,commas(sum(edges$errors)),9.2,ink,TRUE)
      seg(185,107,231,107,line,.78)
      for(i in 1:2) {
         y <- 122+(i-1)*32
         txt(208,y,paste0(edges$state1[i],"–",edges$state2[i]),7.2,c(blue,teal)[i],TRUE)
         txt(208,y+11,commas(edges$errors[i]),8.2,c(blue,teal)[i],TRUE)
      }
      txt(7,201,"Ribbon width counts errors in both directions combined.",6.97,grey,FALSE,"left")
    }
    supp_b <- function(){
       headp(243,9,"b","Recovery of the 12 reference states")
       txt(243,22,"Pooled estimates",7.05,ink,TRUE,"left")
       seg(316,22,334,22,ink,1); seg(316,20.2,316,23.8,ink,.9);seg(334,20.2,334,23.8,ink,.9)
       txt(339,22,"Range across folds",6.95,grey,FALSE,"left")
       txt(502,22,paste(commas(sum(C)),"nuclei"),6.95,ink,TRUE,"right")
       yy <- seq(46,180,length.out=12)
       for(i in which(cls%in%c("MG0","MG2")))rect(242,yy[i]-5.45,261,10.9,tint(cc[i],.09))
       txt(244,34,"State",7.05,grey,TRUE,"left")
       for(i in 1:12)txt(244,yy[i],cls[i],6.95,if(i%in%c(1,3)) cc[i] else ink,i%in%c(1,3),"left")
       for(k in 1:2){
          metric <- c("precision","recall")[k]
          cl <- c(blue,teal)[k]
          x0 <- c(273,392)[k]; x1 <- x0+82
          xx <- scaler(0:1,c(x0,x1))
          txt(x0+45,34,c("Precision (%)","Recall (%)")[k],7.15,cl,TRUE)
          for(v in seq(0,1,.25)){
             seg(xx(v),40,xx(v),186,line,.65)
             txt(xx(v),191.8,round(100*v),6.4,grey)
          }
          for(i in 1:12){
             j <- perf[[metric]][i]
             v <- fold[[metric]][fold$label==cls[i]]
             rect(x0,yy[i]-3.1,xx(j)-x0,6.2,tint(cl,if(i%in%c(1,3)) .82 else .53))
             whisk(xx(min(v)),xx(max(v)),yy[i],ink,1.55,.8)
             txt(x1+25,yy[i],fmt(100*j,1),6.95,if(i%in%c(1,3)) cl else ink,i%in%c(1,3),"right")
          }
       }
       txt(243,203,"Precision uses predicted labels. Recall uses reference labels.",6.85,grey,FALSE,"left")
    }
    supp_c <- function(){
       headp(7,221,"c","Paired eligibility in SEA-AD frontal cortex")
       txt(7,234,"ADNC",6.85,ink,TRUE,"left")
       for(i in 1:3){
          x <- c(36,89,169)[i]
          seg(x,234,x+12,234,colours[i],1.8,c("solid","43","22")[i])
          txt(x+16,234,adg[i],6.85,colours[i],TRUE,"left")
       }
       xx <- scaler(c(0,100),c(31,176))
       yy <- scaler(c(0,100),c(322,246))
       for(p in seq(0,100,25)){
          seg(31,yy(p),176,yy(p),line,.63)
          txt(27,yy(p),p,6.45,grey,FALSE,"right")
       }
       for(t in seq(0,100,20)){
          seg(xx(t),246,xx(t),322,if(t==20)ink else line,.72,if(t==20) "43" else 1)
          txt(xx(t),329,t,6.6,if(t==20)ink else grey,t==20)
       }
       txt(9,284,"Eligible donors (%)",6.8,ink,TRUE,rot=90)
       txt(104,340,"Minimum nuclei per state",6.95,ink,TRUE)
       txt(213,249,"At 20 nuclei",7.05,ink,TRUE)
       for(i in 1:3){
          v <- subset(sel,group==adg[i])
          step_line(xx(v$threshold),yy(v$percent),colours[i],1.57,c("solid","43","22")[i])
          a <- subset(v,threshold==20)
          dot(xx(20),yy(a$percent),2.35,colours[i],white,.62)
          y <- 262+(i-1)*20
          txt(213,y,adg[i],6.8,colours[i],TRUE)
          txt(213,y+8.6,paste0(a$eligible,"/",a$total,"  (",pct(a$eligible/a$total,0),")"),6.95,ink)
       }
       seg(184,318,242,318,line,.8)
       txt(213,328,"34/80 total",7.25,ink,TRUE)
    }
    supp_d <- function(){
       headp(254,221,"d","Reserved marker scores in 34 DFC donors")
       txt(254,234,"MG2-like minus MG0-like score",6.9,grey,FALSE,"left")
       txt(502,234,"One line per donor",6.85,grey,FALSE,"right")
       yy <- scaler(c(-.8,.8),c(326,246))
       for(u in seq(-.8,.8,.4)) {
          seg(282,yy(u),433,yy(u),if(u==0)grey else line,.7,if(u==0)"43" else 1)
          txt(278,yy(u),if(u==0)"0" else fmt(u,1),6.45,grey,FALSE,"right")
       }
       txt(257,286,"Marker score difference",6.85,ink,TRUE,rot=90)
       x0 <- 304;x2 <- 408
       seg(x0,yy(front$held_MG0),x2,yy(front$held_MG2),alpha("#49677D",.48),.78)
       for(k in 1:2){
          x <- c(x0,x2)[k];z <- front[[c("held_MG0","held_MG2")[k]]]
          cl <- c(blue,teal)[k]
          dot(x,yy(z),1.6,alpha(cl,.69),white,.27)
          diamond(x,yy(mean(z)),3.35,ink,white,.74)
          txt(x,338,c("MG0 set (18)","MG2 set (36)")[k],7,cl,TRUE)
       }
       diamond(447,251,2.95,ink)
       txt(454,251,"Mean",6.95,ink,TRUE,"left")
       for(k in 1:2){
          z <- front[[c("held_MG0","held_MG2")[k]]]
          txt(471,266+(k-1)*14,paste(c("MG0","MG2")[k],fmt(mean(z),3,TRUE)),7.15,c(blue,teal)[k],TRUE)
       }
       seg(442,292,501,292,line,.75)
       txt(471,305,"34/34",9.1,teal,TRUE)
       txt(471,316,"Both directions",6.75,ink)
       txt(471,325,"as expected",6.75,ink)
    }
    supp_e <- function(){
       headp(7,360,"e","Regional NAMPT differences in 21 shared donors")
       dot(246,360,2.35,blue)
       txt(252,360,"DFC",6.95,blue,TRUE,"left")
       diamond(281,360,2.95,violet)
       txt(287,360,"MTG",6.95,violet,TRUE,"left")
       rect(322,356.5,7,7,tint(rust,.145));txt(334,360,"Opposite signs",6.9,grey,FALSE,"left")
       txt(502,360,paste("Spearman ρ =",fmt(rho)),7.05,ink,TRUE,"right")
       xx <- seq(40,377,length.out=nrow(share))
       yy <- scaler(c(-1.15,4.66),c(453,373))
       for(i in which(share$DFC*share$MTG<0)) rect(xx[i]-7.6,372,15.2,81,tint(rust,.115))
       for(t in -1:4) {
          seg(31,yy(t),386,yy(t),if(t==0)grey else line,.68,if(t==0)"43" else 1)
          txt(27,yy(t),fmt(t,0),6.65,grey,FALSE,"right")
       }
       txt(9,414,"Paired Δ (log₂ CPM)",6.9,ink,TRUE,rot=90)
       for(i in seq_len(nrow(share))){
          p <- yy(share$DFC[i]); q <- yy(share$MTG[i])
          dx1 <- if(abs(p-q)<5.0)2.15 else 0
          seg(xx[i]-dx1,p,xx[i]+dx1,q,"#7691A0",1.15)
          dot(xx[i]-dx1,p,2.6,blue,white,.57)
          diamond(xx[i]+dx1,q,3.2,violet,white,.59)
          txt(xx[i],460,i,6.6,grey)
       }
       txt(208,472,"Donors ranked by increasing DFC Δ",7.0,ink,TRUE)
       txt(396,381,"Positive Δ",7.15,ink,TRUE,"left")
       for(i in 1:4){
          y <- 397+(i-1)*16
          txt(396,y,c("Both regions","DFC only","MTG only","Neither")[i],7.15,grey,FALSE,"left")
          txt(500,y,c(ov$bothPositive,ov$posOnly1,ov$posOnly2,ov$bothNegative)[i],7.7,
             if(i==1) teal else ink,TRUE,"right")
       }
       seg(396,454,502,454,line,.76)
       txt(396,466,"Shared donors",6.85,ink,TRUE,"left")
       txt(500,466,ov$nBoth,7.4,ink,TRUE,"right")
    }
    supp_plate <- function(){
       new_page()
       supp_a();supp_b();supp_c();supp_d();supp_e()
       stripe(211);stripe(350)
       seg(236,5,236,206,line,.73);seg(248,216,248,345,line,.73)
    }

    # Export the same ten vector panels separately. A small perimeter is left
    # for publication layout. No data are rasterized in these PDF files.
    detail_pdf <- function(code,fun,x0,y0,x1,y1){
      fn <- file.path(out,"Panels",paste0("Figure",code,"_v1.pdf"))
      cairo_pdf(fn,width=(x1-x0)/72,height=(y1-y0)/72,family=face,bg="white",fallback_resolution=600)
      on.exit(dev.off(),add=TRUE)
      grid.newpage()
      pushViewport(viewport(x=ux(-x0),y=unit(1,"npc")+ux(y0),width=ux(W),height=ux(main_h),
          just=c("left","top"),clip="off"))
      fun()
      popViewport()
    }
    dir.create(file.path(out,"Panels"),showWarnings=FALSE)
    detail_pdf("4a",panel_a,0,0,511,137)
    detail_pdf("4b",panel_b,0,138,221,330)
    detail_pdf("4c",panel_c,222,138,511,330)
    detail_pdf("4d",panel_d,0,332,286,482)
    detail_pdf("4e",panel_e,287,332,511,482)
    detail_pdf("S4a",supp_a,0,0,236,210)
    detail_pdf("S4b",supp_b,237,0,511,210)
    detail_pdf("S4c",supp_c,0,212,248,349)
    detail_pdf("S4d",supp_d,249,212,511,349)
    detail_pdf("S4e",supp_e,0,351,511,482)
    verify("Ten standalone vector panels",length(list.files(file.path(out,"Panels")))==10L)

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
      render("Figure4_v1",format_id,main_plate,main_h)
      render("FigureS4_v1",format_id,supp_plate,supp_h)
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
    print_spec <- data.frame(figure=c("Figure 4","Figure S4"),width_mm=width_mm,height_mm=height_mm,
       aspect_ratio="18:17",width_300=round(width_mm*300/25.4),height_300=round(height_mm*300/25.4),
       width_600=round(width_mm*600/25.4),height_600=round(height_mm*600/25.4))
    write_audit(print_spec,"Print_dimensions.csv")
    write_audit(checks,"Checks.csv")
    write_audit(data.frame(file=basename(figs),bytes=file.size(figs),
                           md5=unname(tools::md5sum(figs))),"Rendered_files.csv")
    writeLines(c("AD9 / Result 4 v1 / Stage 4.9 / ROSMAP + SEA-AD",
          paste("Requested font:",face), "Nominal size 180 by 170 mm for both figures. PDF uses integer points.",
          "18 genes, 36 HC3 contrasts and 113 deletion fits per highlighted gene. Alternative models from S31.",
          capture.output(sessionInfo())),file.path(out,"Audit","Session.txt"))
    # 10. Portable ZIP writer for DOCX and a complete rerun archive. The R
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
    docdir <- file.path(out,"Word")
    dir.create(docdir,showWarnings=FALSE)
    w <- tempfile("ad9-word-")
    dir.create(w)
    on.exit(unlink(w,recursive=TRUE),add=TRUE)
    utils::unzip(file.path(input,"Report_layout.zip"),exdir=w)
    dir.create(file.path(w,"word","media"),showWarnings=FALSE)
    pics <- file.path(out,"Figures",c("Figure4_v1_300dpi.png","FigureS4_v1_300dpi.png"))
    targets <- file.path(w,"word","media",c("image3.png","image4.png"))
    stopifnot(all(file.copy(pics,targets)))
    mem <- list.files(w,all.files=TRUE,recursive=TRUE,include.dirs=FALSE)
    dest <- file.path(docdir,"AD9_Result4_Figures_v1.docx")
    zip_files(dest,file.path(w,mem),mem)
    verify("Word layout and two freshly rendered plates",all(c("[Content_Types].xml","_rels/.rels",
             "word/document.xml","word/media/image3.png","word/media/image4.png")%in%mem) &&
           all(tools::md5sum(pics)==tools::md5sum(targets)))
    write_audit(checks,"Checks.csv")
    # Package only this run and its frozen inputs, never unrelated project files.
    ofiles <- list.files(out,recursive=TRUE)
    stopifnot(all(grepl("^(Figures|Panels|Word|Audit)/",ofiles)))
    infile <- c(index$file,"MD5.csv")
    paths <- c(file.path(out,ofiles),file.path(input,infile))
    arcnames <- file.path("AD9_Result4_v1",c(ofiles,file.path("Inputs",infile)))
    srcpath <- file.path(root,"AD9_Result4_v1.R")
    if(file.exists(srcpath)){
       paths <- c(paths,srcpath)
       arcnames <- c(arcnames,"AD9_Result4_v1.R")
    }
    zip_files(file.path(out,"AD9_Result4_rebuilt.zip"),paths,arcnames)

    message("Passed: ",nrow(checks)," checks. Output: ",normalizePath(out,winslash="/"))
    invisible(out)
  }
  main()
})
