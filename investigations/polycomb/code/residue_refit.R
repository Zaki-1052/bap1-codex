# investigations/polycomb/code/residue_refit.R
# Independent check of the strongest repeated three-marker contrast.
# Use direct source labels, coverage and interval means from residue_sources.py.
# Only RNA controls 1,2,4 enter the weights. Do not use their same-index
# mutant libraries or the training controls when measuring the held response.
options(warn=1)
root <- file.path(Sys.getenv("PC"),"results")
rna <- file.path(Sys.getenv("RESEARCH"),"investigations","rna","tables")
rd <- function(name,where=root) read.delim(file.path(where,name),check.names=FALSE,stringsAsFactors=FALSE)
save_tab <- function(d,label) write.table(d,file.path(root,paste0("residue_refit_",label,".tsv")),
                                         sep="\t",row.names=FALSE,quote=FALSE)
gap <- function(x,y,tol=2e-6) {
  stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),all(is.finite(y)))
  d <- max(abs(x-y))
  if(d>=tol) stop(sprintf("Maximum difference %.12g across %d entries",d,length(x)))
  d
}
d <- rd("residue_recount_values.tsv.gz")
prior <- rd("residue_genes_initial_locations.tsv")
plans <- subset(rd("residue_increment_partitions.tsv.gz"),contrast=="K36me2" & method=="plus")
codes <- rd("residue_rotation_codes.tsv.gz")
all_w <- subset(rd("residue_increment_weights.tsv.gz"),criterion=="K36me2" & method=="plus")
all_out <- subset(rd("residue_increment_effects.tsv"),criterion=="K36me2" & method=="plus" &
                         arm=="difference" & library_set=="held")
stopifnot(nrow(d)==760L,nrow(plans)==144L,!anyDuplicated(plans$split),nrow(all_w)==760L,
          identical(d$landmark,prior$landmark),identical(d$landmark,codes$landmark),
          identical(d$id10,all_w$id10),identical(d$id10,codes$id10))
m <- rd("public_rnaseq_biology.tsv",rna)
y <- rd("salmon_joint_unadjusted_normalized_counts.tsv",rna)
counts <- log2(.5+as.matrix(y[match(d$id10,y$gene_id),m$accession]))
stopifnot(all(is.finite(counts)),nrow(m)==24L,identical(colnames(counts),m$accession))
d$gene_control <- rowMeans(counts[,match(paste0("RNAseqLateCtrl",c(1,2,4)),m$public_name)])
gap(d$gene_control,prior$gene_control)
adult <- rd("salmon_joint_adjusted_adult_genotype.tsv",rna)
adult <- adult[match(d$id10,adult$gene_id),]
stopifnot(identical(d$id10,adult$gene_id),all(adult$in_model))
loss <- with(adult,!is.na(padj) & padj<.05 & log2FoldChange<0)
stopifnot(identical(loss,as.logical(prior$adult_genotype_down)))
keep <- m$stage=="p12" | m$public_name%in%paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=4L),c(3,5,6,7))
stopifnot(sum(keep)==18L)
for(g in c("ctrl","mut")){
  total <- rowSums(d[,paste0("adult_",g,"_",1:4,"_N")])
  stopifnot(all(total==prior[[paste0(g,"_total")]]))
}
effect <- function(x,age){
  id <- keep & m$stage==age
  s <- m[id,]
  s$score <- x[id]
  s$genotype <- as.integer(s$condition=="mut")
  s$stratum <- with(s,interaction(sex,age_days,collection_date,birth_date,drop=TRUE))
  fit <- lm(score~stratum+genotype,s)
  c(point=unname(coef(fit)["genotype"]),variance=vcov(fit)["genotype","genotype"],df=df.residual(fit))
}
rna_by_age <- function(w) {
  response <- as.vector(crossprod(w[,1]-w[,2],counts))
  early <- effect(response,"p12")
  late <- effect(response,"adult")
  v <- unname(early["variance"]+late["variance"])
  df <- unname(v^2/(early["variance"]^2/early["df"]+late["variance"]^2/late["df"]))
  both <- rbind(early,late,c(unname(late["point"]-early["point"]),v,df))
  span <- qt(.975,both[,"df"])*sqrt(both[,"variance"])
  data.frame(age=c("early","adult","adult_minus_early"),estimate=both[,"point"],
             low=both[,"point"]-span,high=both[,"point"]+span,df=both[,"df"],row.names=NULL)
}
changes <- function(mark,n) {
  means <- function(g)as.matrix(d[,paste0(mark,"_",g,"_",seq_len(n))])
  means("mut")-means("ctrl")
}
me1 <- changes("me1",4L)
k36 <- changes("k36me2",6L)
tri <- changes("k36me3",6L)
d$all_me1 <- rowMeans(me1)
d$all_tri <- rowMeans(tri)
gap(d$all_me1,prior$all_me1)
gap(d$all_tri,prior$all_tri)
gap(rowMeans(k36),prior$all_k)
vars <- c("gene_control","ln_length","pos","hidden","gc","atac_c","ac_c","ac_d","ub_c","ub_d","all_me1","all_tri")
# Match the marker columns to direct male/female indices and verify the complete design.
decode <- function(x)as.integer(strsplit(as.character(x),",",fixed=TRUE)[[1]])
average <- function(x,label)rowMeans(x[,decode(label),drop=FALSE])
test <- list()
weights <- array(0.,c(nrow(d),2L,nrow(plans)))
made <- c()
for(i in seq_len(nrow(plans))){
  a <- plans[i,]
  di <- decode(a$di)
  h <- decode(a$tri)
  chk <- decode(a$check)
  stopifnot(identical(sort(c(di,h,chk)),1:6),identical(sort(c(decode(a$me1),decode(a$me1_hold))),1:4),
            all(c(di[1],h[1],chk[1])<=3L),all(c(di[2],h[2],chk[2])>3L))
  made <- c(made,paste(a$me1,a$di,a$tri,sep="_"))
  low_m <- pmax(average(me1,a$me1),average(me1,a$me1_hold))<(-.25)
  low_tri <- pmax(average(tri,a$tri),average(tri,a$check))<(-.1)
  up <- pmin(average(k36,a$di),average(k36,a$check))>.1
  code <- 4L*as.integer(low_m)+2L*as.integer(low_tri)+as.integer(up)
  stopifnot(all(code==codes[[paste0("code_",a$split)]]))
  if(a$split==0L)stopifnot(sum(code==7L)==44L,sum(loss&code==7L)==35L,sum(loss&code!=7L)==213L,
                          sum(loss&code==6L)==27L)
  use <- low_m & low_tri
  selected <- up[use]
  design <- as.data.frame(scale(d[use,vars]))
  model <- glm(selected~.,data=design,family=binomial(),control=glm.control(epsilon=1e-12,maxit=120))
  stopifnot(model$converged)
  fit <- fitted(model)
  w <- cbind(selected*(1-fit),(!selected)*fit)
  w <- sweep(w,2,colSums(w),"/")
  weights[use,,i] <- w
  size <- 1/colSums(w^2)
  effect_by_age <- rna_by_age(weights[,,i])
  err <- gap(c(effect_by_age$estimate,size),c(a$early,a$adult,a$age,a$upper_ess,a$lower_ess),tol=2e-5)
  test[[i]] <- data.frame(split=a$split,me1=a$me1,di=a$di,tri=a$tri,check=a$check,
          uses_H3K36me2_index4=4L%in%c(di,chk),upper=sum(code==7),comparison=sum(code==6),
          down_high=sum(loss&code==7),down_low=sum(loss&code==6),early=effect_by_age$estimate[1],
          adult=effect_by_age$estimate[2],age=effect_by_age$estimate[3],
          maximum_difference=err,max_change_error=max(abs(effect_by_age$estimate-c(a$early,a$adult,a$age))))
}
stopifnot(!anyDuplicated(made))
z <- do.call(rbind,test)
stopifnot(sum(!z$uses_H3K36me2_index4)==48L)
save_tab(z,"partitions")
averages <- scores <- list()
for(group in c("all","omit_S8")){
  take <- if(group=="all")rep(TRUE,nrow(z)) else !z$uses_H3K36me2_index4
  w <- apply(weights[,,take,drop=FALSE],1:2,mean)
  gap(colSums(w),c(1,1))
  b <- rna_by_age(w)
  if(group=="all"){
    cat("Maximum difference in 1,520 weights",gap(w,as.matrix(all_w[,c("higher","comparison")])),"\n")
    stopifnot(identical(all_out$age,b$age))
    cols <- c("estimate","low","high","df")
    cat("Maximum difference in RNA results",gap(as.matrix(b[,cols]),as.matrix(all_out[,cols])),"\n")
  }
  rates <- crossprod(w,as.numeric(loss))
  averages[[group]] <- data.frame(group,assignments=sum(take),b,
         min_adult=min(z$adult[take]),max_adult=max(z$adult[take]),min_age=min(z$age[take]),max_age=max(z$age[take]),
         n_high=sum(w[,1]>0),down_high=sum(loss&w[,1]>0),n_other=sum(w[,2]>0),down_other=sum(loss&w[,2]>0),
         rate_high=rates[1],rate_other=rates[2])
  scores[[group]] <- data.frame(group,landmark=d$landmark,id10=d$id10,high=w[,1],other=w[,2],
                         RNA_down=loss)
}
save_tab(do.call(rbind,scores),"weights")
final <- do.call(rbind,averages)
save_tab(final,"groups")
print(final)
cat("Verified",nrow(z)*nrow(d),"classifications and",nrow(z),
    "logistic fits. Largest individual coefficient discrepancy",max(z$max_change_error),"\n")
print(sessionInfo())

