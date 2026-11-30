test_file <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))])
module_dir <- normalizePath(file.path(dirname(test_file), ".."))
source(file.path(module_dir, 'R/OMIX_Gene_Boxplots.R'))
grDevices::pdf(tempfile(fileext='.pdf'))
metadata <- data.frame(Sample=c(paste0('T',1:6),paste0('N',1:6),'TX','NY'),
 Group=c(rep('Tumor',6),rep('Normal',6),'Tumor','Normal'),
 donor_id=c(rep(paste0('D',1:6),2),'DX','DY'),project_id='3',sample_type_code=c(rep('01',6),rep('11',6),'01','11'))
expression <- data.frame(GeneName=c('CD8A','STC1'))
for (i in seq_len(nrow(metadata))) expression[[metadata$Sample[i]]] <- c(i*.3+(i%%3)+i*i*.01, i*.5+(i%%4)+i*i*.02)
expression$T6[2] <- NA_real_
run <- function(e=expression,m=metadata,statistics_mode='within_plot',...) omix_gene_boxplots(e,m,genes=c('CD8A','STC1'),
 categories=c('Tumor','Normal'),donor_matching='required',statistics_mode=statistics_mode,image_dpi=50,...)
expect_error <- function(code, pattern) {
 result <- tryCatch({force(code);NULL},error=function(e) conditionMessage(e))
 stopifnot(!is.null(result),grepl(pattern,result))
}
out <- tempfile();a <- run(output_dir=out,connect_pairs=TRUE)
stopifnot(nrow(a$data)==20,all(a$statistics$n_pairs==5),all(a$statistics$n_tests_in_family==2))
expected_paths <- c(plot_directory='gene_boxplots', statistics='gene_boxplot_statistics.csv',
 expression_long='gene_boxplot_expression_long.csv', summary='gene_boxplot_run_summary.csv',
 donor_pairs='gene_boxplot_donor_pairs.csv', donor_selection_audit='gene_boxplot_donor_selection_audit.csv',
 donor_matching_summary='gene_boxplot_donor_matching_summary.csv')
stopifnot(identical(a$output_files$output_dir, out))
for (field in names(expected_paths)) {
 stopifnot(identical(a$output_files[[field]], file.path(out, expected_paths[[field]])),
           file.exists(a$output_files[[field]]))
}
stopifnot(length(list.files(a$output_files$plot_directory, pattern='\\.png$')) == 2L)
trace('ggsave', where=asNamespace('ggplot2'), tracer=quote(stop('Unexpected PNG export')), print=FALSE)
in_memory <- tryCatch(run(), finally=untrace('ggsave', where=asNamespace('ggplot2')))
stopifnot(identical(in_memory$output_files, list()), length(in_memory$plots)==2L,
          identical(in_memory$statistics, a$statistics))
# Unrequested rows do not affect complete-panel matching, results, or row order.
extra <- expression[1, , drop=FALSE]
extra$GeneName <- 'unrequested'
extra$T1 <- NA_real_
expanded <- rbind(extra, expression[2:1, , drop=FALSE])
expanded_out <- tempfile(); expanded_result <- run(e=expanded, output_dir=expanded_out, connect_pairs=TRUE)
stopifnot(identical(expanded_result$statistics, a$statistics),
          identical(expanded_result$data, a$data),
          identical(read.csv(file.path(expanded_out, 'gene_boxplot_donor_pairs.csv')),
                    read.csv(file.path(out, 'gene_boxplot_donor_pairs.csv'))),
          identical(read.csv(file.path(expanded_out, 'gene_boxplot_donor_selection_audit.csv')),
                    read.csv(file.path(out, 'gene_boxplot_donor_selection_audit.csv'))))
for (g in c('CD8A','STC1')) {
 x <- as.numeric(expression[expression$GeneName==g,paste0('T',1:5)])
 y <- as.numeric(expression[expression$GeneName==g,paste0('N',1:5)])
 stopifnot(isTRUE(all.equal(a$statistics$p_value[a$statistics$gene==g],wilcox.test(x,y,paired=TRUE,exact=FALSE,correct=TRUE)$p.value)))
}
stopifnot(isTRUE(all.equal(a$statistics$p_adj,p.adjust(a$statistics$p_value,'BH'))))
b <- run(e=expression[c(2,1),c(1,15:2)],m=metadata[14:1,])
stopifnot(identical(a$statistics,b$statistics))
t <- run(statistical_method='paired-t-test')
for (g in c('CD8A','STC1')) {
 x <- as.numeric(expression[expression$GeneName==g,paste0('T',1:5)]);y <- as.numeric(expression[expression$GeneName==g,paste0('N',1:5)])
 stopifnot(isTRUE(all.equal(t$statistics$p_value[t$statistics$gene==g],t.test(x,y,paired=TRUE)$p.value)))
}
audit <- read.csv(file.path(out,'gene_boxplot_donor_selection_audit.csv'))
stopifnot(sum(audit$reason=='unmatched_donor')==3,sum(audit$reason=='incomplete_requested_gene_panel')==1)
none <- run(statistics_mode='none');stopifnot(all(is.na(none$statistics$p_value)),all(none$statistics$status=='not_requested'))
z <- expression
for (i in 1:5) z[[paste0('T',i)]] <- z[[paste0('N',i)]]
zero <- run(e=z);stopifnot(all(zero$statistics$status=='all_zero_differences'),all(is.na(zero$statistics$p_value)))
constant <- expression
for(i in 1:5) constant[[paste0('T',i)]] <- constant[[paste0('N',i)]]+2
ct <- run(e=constant,statistical_method='paired-t-test');stopifnot(all(ct$statistics$status=='not_estimable'))
expect_error(run(m=metadata[,setdiff(names(metadata),'donor_id')]),'requires|requires|Matching requires')
bad <- metadata;bad$donor_id[1] <- '';expect_error(run(m=bad),'Missing or invalid')
for (field in c('donor_id','project_id')) {
 for (missing in list(NA_character_, 'NA', ' na ', '')) {
  bad <- metadata; bad[[field]][1] <- missing; expect_error(run(m=bad),'Missing or invalid')
 }
}
generic <- metadata[,c('Sample','Group','donor_id')]
generic$Group <- ifelse(generic$Group == 'Tumor', 'Before treatment', 'After treatment')
generic_result <- omix_gene_boxplots(expression,generic,genes=c('CD8A','STC1'),
 categories=c('Before treatment','After treatment'),donor_matching='required',
 statistics_mode='within_plot',image_dpi=50)
stopifnot(isTRUE(all.equal(generic_result$statistics$p_value,a$statistics$p_value)),
          all(generic_result$statistics$n_pairs==5))
multi <- metadata; multi$project_id <- ifelse(multi$donor_id == 'D2', 'cohort2','cohort1')
multi$donor_id[multi$donor_id == 'D2'] <- 'D1'
multi_result <- run(m=multi, connect_pairs=TRUE)
stopifnot(all(multi_result$statistics$n_pairs==5),
          length(unique(multi_result$data$pair_id))==5)
bad <- metadata;bad$donor_id[2] <- bad$donor_id[1];expect_error(run(m=bad),'Multiple eligible')
expect_error(run(e=expression[1,,drop=FALSE]),'genes missing')
expect_error(run(m=rbind(metadata,metadata[1,])),'Duplicate sample')
expect_error(run(e=rbind(expression,expression[1,])),'unique gene')
expect_error(run(e=rbind(expanded,extra)),'unique gene')
expect_error(run(minimum_samples_per_category=6),'Too few')
expect_error(run(statistical_method='anova'),'requires paired')
expect_error(run(statistics_mode='precomputed_deg'),'cannot annotate')
expect_error(omix_gene_boxplots(expression,metadata,genes='CD8A',connect_pairs=TRUE),'require donor_matching')
# Existing independent mode preserves its established hidden-statistics behavior.
e <- read.delim(file.path(module_dir,'tests/fixtures/expression.tsv'),check.names=FALSE);m <- read.delim(file.path(module_dir,'tests/fixtures/sample_metadata.tsv'))
r <- omix_gene_boxplots(e,m,genes='GeneA',statistics_mode='none',output_dir=tempfile(),image_dpi=50)
stopifnot(nrow(r$statistics)>0)
r <- omix_gene_boxplots(e,m,genes='GeneA',statistics_mode='within_plot',image_dpi=50);stopifnot(nrow(r$statistics)>0)
cat('Paired boxplot selection, alignment, statistics, exclusions and legacy-none tests passed\n')
