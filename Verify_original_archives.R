# AD9 | Upstream source | AD9_Result3_v2/Audit/Verify_original_archives.R
# Optional source verification. This is independent of the standalone figure code.
# Point root at the unpacked v2 package and the two original project ZIP archives.
# source("E:/AD9/AD9_Result3_v2/Audit/Verify_original_archives.R", encoding="UTF-8")
# Only aggregate check results are returned. No source subject IDs are written.
local({
  verify_sources <- function(){
    root <- Sys.getenv("AD9_ROOT",unset="E:/AD9/")
    input <- file.path(root,"AD9_Result3_v2","Inputs")
    z1 <- Sys.getenv("AD9_SUN_ZIP",unset=file.path(root,"14_Result1_Sun_PFC_v3.1.zip"))
    z2 <- Sys.getenv("AD9_DRAWS_ZIP",unset=file.path(root,"AD9_Stage2_1.zip"))
    if(!all(file.exists(c(z1,z2)))) stop("This optional audit needs the two original ZIP files. The main figure script does not.")
    tmp <- tempfile("sun-v2-")
    dir.create(tmp)
    on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
    member <- function(z,leaf){
      files <- utils::unzip(z,list=TRUE)$Name
      hit <- files[basename(files)==leaf]
      stopifnot(length(hit)==1L)
      utils::unzip(z,files=hit,exdir=tmp,junkpaths=TRUE)
      file.path(tmp,leaf)
    }
    load_in <- function(n) read.csv(file.path(input,n),fileEncoding="UTF-8-BOM")
    p <- read.csv(member(z1,"PFC_donor_counts.csv"))
    p <- p[p$MG0>=20 & p$MG2>=20,]
    tab <- read.csv(member(z1,"TMM_MIN20.csv"))
    d <- load_in("ROSMAP_NAMPT.csv")
    genes <- load_in("Table_S1_Paired_expression.csv")$gene
    mat <- readRDS(member(z1,"PFC_raw_5ef72c790751_281a4b7ad6c2.rds"))$state_counts
    stopifnot(nrow(mat)==16228,nrow(p)==113,nrow(d)==113)
    # Match on paired unnormalized totals, both nucleus counts, and diagnosis.
    keys <- c(paste0(p$subject_id,"@MG0"),paste0(p$subject_id,"@MG2"))
    totals <- colSums(mat[,keys])
    key <- paste(head(totals,113),tail(totals,113),p$MG0,p$MG2,p$diagnosis)
    idx <- match(paste(d$lib0,d$lib2,d$n0,d$n2,d$group),key)
    stopifnot(!anyDuplicated(key),!anyNA(idx),!anyDuplicated(idx))
    keys <- keys[c(idx,idx+113)]
    stopifnot(max(abs(tab$factor[match(keys,tab$library)]-c(d$nf0,d$nf2)))<1e-12)
    cc <- mat[genes,keys]
    extracted <- data.frame(id=rep(d$id,each=length(genes)),gene=rep(genes,nrow(d)),
          MG0=c(cc[,1:113]),MG2=c(cc[,114:226]))
    counts <- load_in("Paired_18_counts.csv")
    stopifnot(isTRUE(all.equal(counts,extracted,tolerance=0)))
    a <- read.csv(member(z2,"26_equal_nuclei_draws.csv"))
    b <- load_in("Equal_nuclei_draws.csv")
    stopifnot(isTRUE(all.equal(a[,names(b)],b,tolerance=0)))
    message("PASS: 113 unique donors, 226 TMM factors, 4,068 counts and 2,000 gene-draw records.")
    invisible(TRUE)
  }
  verify_sources()
})
