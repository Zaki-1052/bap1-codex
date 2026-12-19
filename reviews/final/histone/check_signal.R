# reviews/final/histone/check_signal.R
# Verify the full-peak prevalence and contrasts. Test whether the comparison
# transfers when other adult controls define the matching levels.
w <- file.path(Sys.getenv("RESEARCH"),"reviews/final/histone")
load_table <- function(x) read.delim(file.path(w,x),check.names=FALSE)
save_table <- function(x,file)write.table(x,file.path(w,file),sep="\t",row.names=FALSE,quote=FALSE)
z <- load_table("counts.tsv.gz")
samples <- load_table("libraries.tsv")
samples <- samples[samples$reference=="lab",]
samples <- samples[order(samples$condition,samples$pair),]
stopifnot(all(samples$pair==rep(1:6,2)),all(samples$condition==rep(c("control","mutant"),each=6)))
s <- load_table("signal.tsv")
tests <- load_table("tests.tsv.gz")
rates <- load_table("enrichment.tsv")
y <- as.matrix(z[,samples$sample])
cpm <- t(t(y)*1e6/samples$unique)
log_counts <- log2(cpm+.25)
ctrl <- which(samples$condition=="control")
mut <- which(samples$condition=="mutant")
days <- samples$collection_date[ctrl]
stopifnot(all(days==samples$collection_date[mut]),length(unique(days))==4L)
regions <- split(seq_len(nrow(z)),z$region)
decile <- function(x)cut(x,breaks=quantile(x,seq(0,1,.1)),include.lowest=TRUE,labels=FALSE)
make_groups <- function(x,key) {
    i <- x$group==if (key=="up_vs_dn") "up" else key
    list(query=i,ref=if (key=="up_vs_dn") x$group=="dn" else !i)
}
standardize <- function(g,h) {
    a <- tabulate(h[g$query],max(h))
    b <- tabulate(h[g$ref],max(h))
    v <- (a*b)/pmax(1,a+b)
    group_weights <- function(sub,sizes) {
        u <- v[h]*sub/pmax(1,sizes[h])
        u/sum(u)
    }
    a1 <- group_weights(g$query,a)
    b1 <- group_weights(g$ref,b)
    stopifnot(max(abs(rowsum(a1-b1,group=h)))<1e-10)
    cbind(group=a1,others=b1,difference=a1-b1)
}
n_checks <- 0L
n_effects <- 0L
held <- list()
for(region in names(regions)) {
    i <- regions[[region]]
    x <- z[i,]
    v <- log_counts[i,]
    h <- cpm[i,]
    for (key in c("up","dn","up_vs_dn")) {
        g <- make_groups(x,key)
        for (norm in c("none","TMM")) {
            rows <- tests[tests$method==norm & tests$region==region,]
            stopifnot(identical(rows$dev_id,x$dev_id))
            for (dir in c("up","dn")) {
                a <- g$query & rows$eligible
                b <- g$ref & rows$eligible
                hits <- rows$q<.05 & ((rows$coefficient>0)==(dir=="up"))
                l <- rates[rates$region==region & rates$norm==norm & rates$scope=="all" &
                           rates$group==key & rates$response==dir,]
                stopifnot(nrow(l)==1, sum(a&hits)==l$hits, sum(b&hits)==l$ref_hits,
                          sum(a)==l$n, sum(b)==l$ref_n)
                n_checks <- n_checks+1L
            }
        }
        length_bin <- decile(log2(x$width))
        late_bin <- decile(x$Conc_late-log2(x$width))
        for (adjust in c("none","marks","signal_width","joint")) {
            blocks <- switch(adjust,none=rep(1L,nrow(x)),marks=as.integer(factor(x$state)),
                signal_width=as.integer(interaction(late_bin,length_bin)),
                joint=as.integer(interaction(x$state,late_bin,length_bin)))
            weight <- standardize(g,blocks)
            for (metric in c("mean_logCPM","log_mean_CPM")) {
                a <- if (metric=="mean_logCPM") crossprod(weight[,1:2],v) else log2(crossprod(weight[,1:2],h))
                d <- a[,mut]-a[,ctrl]
                d <- rbind(d,difference=d[1,]-d[2,])
                date_effect <- t(rowsum(t(d),days,reorder=TRUE)/as.numeric(table(days)))
                out <- s[s$region==region & s$series=="lab_six" & s$scope=="all" &
                           s$contrast==key & s$standardize==adjust & s$metric==metric,]
                stopifnot(nrow(out)==3,all(out$arm==rownames(d)),max(abs(out$effect-rowMeans(d)))<1e-9,
                          max(abs(out$date_mean-rowMeans(date_effect)))<1e-9)
                n_effects <- n_effects+3L
            }
        }
        if(region!="full")next
        # Selection and evaluation H2AK119ub samples are disjoint by collection.
        for (training in c("younger","older")) {
            train <- if(training=="younger") c(1L,3L,4L) else c(2L,5L,6L)
            test <- setdiff(1:6,train)
            stopifnot(!length(intersect(days[train],days[test])))
            z_train <- log2(rowMeans(h[,ctrl[train]])+.25)-log2(x$width)
            for (spec in c("development","held_control","both","no_balance")) {
                parts <- switch(spec,development=interaction(length_bin,x$state,late_bin),
                    held_control=interaction(length_bin,x$state,decile(z_train)),
                    both=interaction(length_bin,x$state,late_bin,decile(z_train)),
                    no_balance=rep(1L,nrow(x)))
                ww <- standardize(g,as.integer(parts))
                test_values <- crossprod(ww,v)
                for (arm in colnames(ww)) {
                    triplet <- test_values[arm,mut[test]]-test_values[arm,ctrl[test]]
                    held[[length(held)+1L]] <- data.frame(contrast=key,adjust=spec,train=training,
                         arm=arm,train_size=sum(ww[,1]>0),ref_size=sum(ww[,2]>0),
                         ess=1/sum(ww[,1]^2),ref_ess=1/sum(ww[,2]^2),
                         external=sum(ww[,arm]*(x$Conc_late-log2(x$width))),trained=sum(ww[,arm]*z_train),
                         held_ctrl=mean(test_values[arm,ctrl[test]]),held_mut=mean(test_values[arm,mut[test]]),
                         effect=mean(triplet),minimum=min(triplet),maximum=max(triplet))
                }
            }
        }
    }
}
d <- do.call(rbind,held)
print(d[d$arm=="difference",],digits=4,row.names=FALSE)
save_table(d,"held.tsv")
stopifnot(n_checks==24L,n_effects==144L)
cat(n_checks,"frequency cells and",n_effects,"sample effects confirmed\n")

# Compare central and remaining signal in the very same developmental regions.
i <- regions$summit
j <- regions$full[match(z$dev_id[i],z$dev_id[regions$full])]
stopifnot(!anyNA(j),all(z$group[j]==z$group[i]),all(z$chrom[j]==z$chrom[i]))
ok <- z$start[j]<=z$start[i] & z$end[j]>=z$end[i] & z$width[j]>401L
i <- i[ok]
j <- j[ok]
stopifnot(all(y[j,]>=y[i,]), all(z$end[i]-z$start[i]==401L))
print(table(z$group[i]))
out <- values <- list()
for(key in c("up","dn","up_vs_dn")) {
    g <- make_groups(z[i,],key)
    for(metric in c("share","odds")) {
        per_region <- function(idx) {
            core <- colSums(y[i[idx],])
            whole <- colSums(y[j[idx],])
            if(metric=="share") 100*core/whole else log2(core/(whole-core))
        }
        val <- rbind(group=per_region(g$query),others=per_region(g$ref))
        val <- rbind(val,difference=val[1,]-val[2,])
        for(arm in rownames(val)) {
            e <- val[arm,mut]-val[arm,ctrl]
            by_date <- tapply(e,days,mean)
            half <- sd(by_date)/2*qt(.975,3)
            out[[length(out)+1L]] <- data.frame(contrast=key,metric=metric,arm=arm,
                n=sum(g$query),ref_n=sum(g$ref),ctrl=mean(val[arm,ctrl]),mut=mean(val[arm,mut]),effect=mean(e),
                pair_min=min(e),pair_max=max(e),date_mean=mean(by_date),lo=mean(by_date)-half,hi=mean(by_date)+half)
            values[[length(values)+1L]] <- data.frame(contrast=key,metric=metric,arm=arm,
                sample=samples$sample,signal=val[arm,])
        }
    }
}
a <- do.call(rbind,out)
print(a,digits=4)
save_table(a,"summit_share.tsv")
save_table(do.call(rbind,values),"summit_samples.tsv")
print(sessionInfo())
cat("PASS\n")
