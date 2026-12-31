#!/usr/bin/env Rscript
# Rebuild the article-level candidate from Ran et al.'s intervention-level map.
# Run from this data directory: Rscript prepare-food.R
suppressPackageStartupMessages(library(readxl))
items <- c('Changed consumption of animal sourced foods','Changed consumption of plant-based foods',
 'Greenhouse gas emissions','Willingness to pay for organic products/products with less use of pesticides',
 'Changed consumption of organic products/products with less pesticide use',
 'Change consumption of climate certified products/products with less Greenhouse gas emissions',
 'Changed consumption of products of local origin','Willingness to pay for products of local origin',
 'Willingness to pay for climate certified products/products with less Greenhouse gas emissions',
 'Willingness to pay for animal sourced foods','Water use')
d <- read_excel('original/ran-2024-map.xlsx',sheet='5.Database',.name_repair='minimal')
stopifnot(nrow(d)==267L,!anyNA(d$Item),!anyNA(d$Year),!anyNA(d$Bibliography))
# An unknown outcome field must not silently become an all-zero response.
raw_outcome_field <- d[['Outcomes measured including proxies']]
stopifnot(!anyNA(raw_outcome_field),all(nzchar(trimws(as.character(raw_outcome_field)))))
outcomes <- strsplit(gsub('\r','',as.character(d[['Outcomes measured including proxies']]),fixed=TRUE),'\n',fixed=TRUE)
intervention_Y <- vapply(items,function(z) vapply(outcomes,function(t) as.integer(z %in% trimws(t)),integer(1)),integer(nrow(d)))
keys <- unique(as.character(d$Item))
year <- vapply(keys,function(k) { v<-unique(as.integer(d$Year[d$Item==k])); stopifnot(length(v)==1L); v },integer(1))
bib <- vapply(keys,function(k) { v<-unique(as.character(d$Bibliography[d$Item==k])); stopifnot(length(v)==1L); v },character(1))
Y <- t(vapply(keys,function(k) as.integer(colSums(intervention_Y[d$Item==k,,drop=FALSE])>0L),integer(length(items))))
dimnames(Y) <- list(keys,items)
stopifnot(nrow(Y)==227L,ncol(Y)==11L,sum(Y)==399L,sum(rowSums(Y)==0)==17L)
panel <- data.frame(record_id=keys,publication_year=year,bibliography_as_mapped=bib,Y,check.names=FALSE)
dir.create('prepared',showWarnings=FALSE)
saveRDS(list(Y=Y,X=data.frame(year_dec=(year-2018)/10),year=year,bib=bib,panel=panel),'prepared/food-input.rds')
write.csv(panel,'prepared/food-panel.csv',row.names=FALSE,na='')
cat('Food: 267 intervention rows ->',nrow(Y),'article records x',ncol(Y),'items;',sum(Y),'coded presences\n')
