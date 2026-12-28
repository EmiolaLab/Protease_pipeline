# Protease_pipeline
R-script to identify distribution of protease families across a curated host-associated genus set

**Read MEROPS headers and host-associated genus list**

`library(dplyr)`

`x <- grep("^>", readLines("peptidase_seq_header.txt"), value = TRUE)`

`tax <- read.csv("host_associated_bacteria_nonredundant.csv",stringsAsFactors = FALSE,check.names = FALSE)`

**Extract organism name from MEROPS headers**

`This will also handle nested text such as Pseudomonas sp. (strain NK87)`

`species <- sub(".*\\(([^()]*(?:\\([^()]*\\)[^()]*)*)\\)\\s*\\[[^]]+\\].*","\\1",x,perl = TRUE)`

`species <- trimws(gsub("[{}]", "", species))`

**Extract genus. This also handles names beginning with "Candidatus"**

`genus <- sub("^(?:Candidatus\\s+)?([^ ]+).*","\\1",species,perl = TRUE)`

**Create nonredundant genus-to-phylum lookup**

`tax_lookup <- unique(tax[, c("Genus", "Phylum")])`

`tax_lookup$Genus <- trimws(tax_lookup$Genus)`

`tax_lookup$Phylum <- trimws(tax_lookup$Phylum)`

`tax_lookup <- tax_lookup[!duplicated(tolower(tax_lookup$Genus)),]`

**Correct historical/old species names with new nomenclature**

`alias <- read.csv("species_aliases.csv",stringsAsFactors = FALSE)`

`binomial <- tolower(sub("^(?:Candidatus\\s+)?([^ ]+ [^ ]+).*","\\1",species,perl = TRUE))`

`a <- match(binomial,tolower(trimws(alias$Old_species)))`

`genus[!is.na(a)] <- trimws(alias$Current_genus[a[!is.na(a)]])`


**Match corrected genus names to the host-associated list**

`i <- match(tolower(genus),tolower(tax_lookup$Genus))`

`keep <- !is.na(i)`

**Final retained MEROPS records. This is the output found in Table S2**

`results <- data.frame(
 "MEROPS ID" = sub("^>(\\S+).*", "\\1", x[keep]),
  Species = species[keep],
  Genus = tax_lookup$Genus[i[keep]],
  Phylum = tax_lookup$Phylum[i[keep]],
  Protease_family = sub(
    ".*#([^#]+)#.*",
    "\\1",
    x[keep]
  ),
  check.names = FALSE
)`

`write.table(results, file = "filtered_host_MEROPS_table.txt", sep = '\t', quote = F,col.names = T)`

**Filter to obtain protease families enriched in Bacteroidota**

`data <- results[,4:5]`

`distribution <- as.data.frame(table(data))`

**Retain protease families with more than 200 Bacteroidota-associated MEROPS records**

`Bacteroides_protease <- distribution[grep("Bacteroidota", distribution$Phylum),]`

`Bacteroides_protease <- Bacteroides_protease[which(Bacteroides_protease$Freq > 200),]`

`B_family <- data[data$Protease_family %in% unique(Bacteroides_protease$Protease_family), ]`

`B_family <- B_family %>% count(Protease_family, Phylum) %>% group_by(Protease_family) %>% mutate(RelAbundance = n / sum(n))`

`write.table(B_family, file = "MEROPS_family_phylum_distribution.txt", sep = '\t', quote = F,col.names = T)`

## UniProtKB ANALYSIS

`rm(list=ls())`

`tax <- read.csv("host_associated_bacteria_nonredundant.csv")`

`#The input files are the hits of C10, C25, M49, and S46 when UniProtKB was queried using 
the following Pfam Identifiers: PF01640 (C10), PF01364 (C25), PF03571 (M49), and PF10459 (S46)`

`files <- c(C10="C10_uniprot.tsv", C25="C25_uniprot.tsv", M49="M49_uniprot.tsv", S46="S46_uniprot.tsv")`

```r
d <- do.call(rbind, lapply(names(files), function(f) {
  x <- read.delim(files[f], check.names=FALSE)
  x$Family <- f
  x
}))
```

**Extract the current genus from UniProt taxonomy**

``d$Genus <- sub(".*(?:^|, )([^,]+) \\(genus\\).*", "\\1", d$`Taxonomic lineage`, perl=TRUE)``

`d$key <- tolower(d$Genus) #Case-insensitive match to the 433 host-associated genera`

`tax$key <- tolower(tax$Genus)`

`d <- merge(d, tax[c("key", "Phylum")], by="key")`

**Count entries and calculate the phylum distribution within each family**

`out <- aggregate(Entry ~ Family + Phylum, d, length)`

`names(out)[3] <- "UniProt_entries"`

`out$Prop <- round(out$UniProt_entries / ave(out$UniProt_entries, out$Family, FUN=sum), 2)`


