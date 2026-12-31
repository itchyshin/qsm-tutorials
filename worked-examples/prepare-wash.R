#!/usr/bin/env Rscript
# Rebuild study-level WASH matrix from the source workbook S6.
# Run from this data directory: Rscript prepare-wash.R
suppressPackageStartupMessages(library(readxl))
d <- read_excel('original/wash-original-supplement-S6.xlsx',sheet='Evidence database',skip=4,.name_repair='minimal')
type <- as.character(d[['Part of a broader study?']])
singles <- d[which(type=='No'),,drop=FALSE]
linked <- d[which(type=='Yes'),,drop=FALSE]
summaries <- d[which(type=='Summary line for linked publications'),,drop=FALSE]
# Confirm that each summary reflects all linked publications before using it.
themes <- function(v) trimws(strsplit(as.character(v),'|',fixed=TRUE)[[1]])
stopifnot(nrow(singles)==433L,nrow(linked)==66L,nrow(summaries)==30L,
          setequal(unique(linked[['Study link ID']]),summaries[['Study link ID']]))
for (i in seq_len(nrow(summaries))) {
 group <- linked[linked[['Study link ID']]==summaries[['Study link ID']][i],,drop=FALSE]
 combined <- unique(unlist(lapply(group[['Outcomes']],themes)))
 stopifnot(setequal(themes(summaries[['Outcomes']][i]),combined))
 x <- group[['Intervention with GESI component']]
 stopifnot(all(x %in% c('Yes','No')),
           summaries[['Intervention with GESI component']][i] == if('Yes' %in% x) 'Yes' else 'No')
}
# The source note instructs selecting single studies and summary rows.
# Summaries sorted by link ID reproduce candidate fit order.
summaries <- summaries[order(summaries[['Study link ID']]),,drop=FALSE]
d <- rbind(singles,summaries)
stopifnot(nrow(d)==463L,sum(d[['Part of a broader study?']]=='No')==433L,
          sum(d[['Part of a broader study?']]=='Summary line for linked publications')==30L,
          all(d[['Intervention with GESI component']] %in% c('Yes','No')))
raw_outcomes <- as.character(d[['Outcomes']])
stopifnot(!anyNA(raw_outcomes))
tok <- lapply(strsplit(raw_outcomes,'|',fixed=TRUE),trimws)
items <- sort(unique(unlist(tok,use.names=FALSE)))
Y25 <- vapply(items,function(z) vapply(tok,function(v)as.integer(z %in% v),integer(1)),integer(nrow(d)))
Y <- Y25[,colSums(Y25)>=10,drop=FALSE]
x <- as.integer(d[['Intervention with GESI component']]=='Yes')
stopifnot(ncol(Y25)==25L,ncol(Y)==21L,sum(x)==105L)
record_id <- sprintf('study_%03d',seq_len(nrow(d)))
outcomes <- data.frame(record_id=record_id,Y25,check.names=FALSE)
inclusion <- data.frame(record_id=record_id,gesi=x)
dir.create('prepared',showWarnings=FALSE)
write.csv(outcomes,'prepared/wash-outcomes.csv',row.names=FALSE,na='')
write.csv(inclusion,'prepared/wash-inclusion.csv',row.names=FALSE,na='')
write.csv(data.frame(record_id=record_id,publication_id=d[['Publication ID']],study_link_id=d[['Study link ID']],row_type=d[['Part of a broader study?']]),'prepared/wash-study-crosswalk.csv',row.names=FALSE,na='')
cat('WASH:',nrow(Y),'studies x',ncol(Y25),'outcomes;',ncol(Y),'retained; inclusion:',sum(x),'Yes and',sum(x==0),'No.\n')
