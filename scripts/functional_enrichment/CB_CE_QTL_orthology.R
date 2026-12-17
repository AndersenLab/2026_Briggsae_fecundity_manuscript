library(readr)
library(stringr)
library(dplyr)
library(tidyr)

# Orthogroups between CB QX1410 and CE N2
orthos <- readr::read_tsv("../../processed_data/functional_enrichment/orthofinder_output/Orthogroups.tsv") %>% dplyr::rename(QX1410 = c_briggsae.QX1410_20250929.csq.longest.nomito.prot, N2 = N2.PRJNA13758.WS283.csq.PCfeaturesOnly.longest.protein)

# Read in briggsae genes
gffCB <- ape::read.gff("../../processed_data/genomic_resources/c_briggsae.QX1410_20250929.csq.gff") %>% dplyr::filter(seqid != "MtDNA")

# Cleaning GFF
allQX <- gffCB %>%
  dplyr::filter(type=="mRNA") %>%
  dplyr::select(chrom = seqid, start, end, attributes) %>%
  dplyr::filter(grepl("biotype=protein_coding", attributes)) %>%
  tidyr::separate(attributes, into=c("tran","rest"), sep = ";Parent=gene:") %>%
  dplyr::mutate(tran = gsub("ID=", "", tran)) %>%
  tidyr::separate(rest, into = c("QX1410", "blah"), sep = ";sequence_name") %>%
  dplyr::select(tran,QX1410, chrom, start, end)

# Isolating briggsae genes in QTL
qtl_genes_cb <- allQX %>% dplyr::filter(chrom == "X" & start <= 16163640 & end >= 14531153) %>% 
  dplyr::distinct(QX1410) %>% dplyr::pull() # 311 genes in QTL 

# Annotating if briggsae genes are in the fecundity QTL or not
qx_qtl_genes <- allQX %>% dplyr::mutate(in_brig_qtl = ifelse(QX1410 %in% qtl_genes_cb, TRUE, FALSE)) %>% dplyr::select(tran, in_brig_qtl) %>%
  dplyr::mutate(tran = gsub("transcript:", "transcript_", tran))

# Adding qtl gene presence information to the orthos matrix
orthos_cb_qtl <- orthos %>% tidyr::separate_rows(QX1410, sep = ", ") %>%
  dplyr::left_join(qx_qtl_genes, by = c("QX1410" = "tran"))

# Read in elegans genes
gffCE <- ape::read.gff("../../processed_data/genomic_resources/c_elegans.PRJNA13758.WS283.csq.PCfeaturesOnly.longest.gff3") 

# Cleaning GFF
allN2 <- gffCE %>%
  dplyr::filter(type=="mRNA") %>%
  dplyr::select(chrom = seqid, start, end, attributes) %>%
  tidyr::separate(attributes, into=c("tran","rest"), sep = ";") %>%
  dplyr::mutate(tran = gsub("ID=", "", tran)) %>%
  dplyr::mutate(tran = gsub("transcript:", "transcript_", tran)) %>%
  dplyr::select(-rest) %>%
  dplyr::rename(N2 = tran)

# Isolating elegans genes in fecundity QTL
qtl1 <- list(chrom = "I",   start = 13512687, end = 14195881)
qtl2 <- list(chrom = "II",  start = 4171,     end = 758213)
qtl3 <- list(chrom = "V",   start = 7887491,  end = 16016868)

qtl_genes_ce <- allN2 %>%
  dplyr::filter((chrom == qtl1$chrom & start <= qtl1$end & end >= qtl1$start) | (chrom == qtl2$chrom & start <= qtl2$end & end >= qtl2$start) | (chrom == qtl3$chrom & start <= qtl3$end & end >= qtl3$start)) %>% 
  dplyr::distinct(N2) %>% dplyr::pull() # 2,400 genes in all three QTL

# Annotating if elegans genes are in fecundity QTL or not
n2_qtl_genes <- allN2 %>% dplyr::mutate(in_eleg_qtl = ifelse(N2 %in% qtl_genes_ce, TRUE, FALSE)) %>% dplyr::select(N2, in_eleg_qtl)

# Adding qtl gene presence information to the orthos matrix
orthos_cb_ce_qtl <- orthos_cb_qtl %>% tidyr::separate_rows(N2, sep = ", ") %>%
  left_join(n2_qtl_genes, by = "N2") %>%
  dplyr::mutate(in_both_QTL = ifelse(in_brig_qtl == TRUE & in_eleg_qtl == TRUE, TRUE, FALSE)) %>%
  dplyr::mutate(N2 = gsub("transcript_", "", N2),
                QX1410 = gsub("transcript_", "", QX1410)) %>%
  dplyr::arrange(desc(in_both_QTL)) %>%
  dplyr::rename(`N2 genes` = N2, `QX1410 genes` = QX1410, `In C. briggsae QTL` = in_brig_qtl, `In C. elegans QTL` = in_eleg_qtl, `In both QTL` = in_both_QTL)

# Write table
# write.table(orthos_cb_ce_qtl, "../../tables/supplementary/orthology_CB_CE_fecundity_QTL.tsv", col.names = T, row.names = F, quote = F)

# Adding CB and CE gene names to the table 
n2_seq_gene <- readr::read_tsv("../../processed_data/genomic_resources/N2_geneName_seqName.tsv", col_names = c("gene_name","seq_name"))
qx_seq_gene <- readr::read_tsv("../../processed_data/genomic_resources/QX1410_geneName_seqName.tsv", col_names = c("seq_name","gene_name")) %>% dplyr::select(gene_name, seq_name)

shared_orthos <- orthos_cb_ce_qtl %>% dplyr::filter(`In both QTL` == TRUE) %>%
  dplyr::select(N2 = `N2 genes`, QX1410 = `QX1410 genes`) %>%
  dplyr::mutate(N2 = sub("\\.[^.]*$", "", N2)) %>% # removing trailing isoform numbers
  dplyr::mutate(N2 = sub("[A-Za-z]+$", "", N2)) %>% # removing trailing letters
  dplyr::mutate(QX1410 = sub("\\.[^.]*$", "", QX1410)) %>% # removing trailing isoform numbers
  dplyr::left_join(n2_seq_gene, by = c("N2" = "seq_name")) %>%
  dplyr::select(N2_gene_name = gene_name, QX1410) %>%
  dplyr::left_join(qx_seq_gene, by = c("QX1410" = "seq_name")) %>%
  dplyr::select(N2_gene_name, QX1410_gene_name = gene_name)
  

