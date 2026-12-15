library(DESeq2)
library(tximport)
library(ggplot2)
library(openxlsx)
library(data.table)
library(ggrepel)
library(reshape2)
library(betareg)
library(openxlsx)

out_dir <- "~/Documents/projects/coutinholab/flyseq/results/isoform_expression/"

dir.create(out_dir, recursive = T, showWarnings = F)

# get the quant files
quant_files <- list.files("~/Documents/projects/coutinholab/flyseq/quants/",
                          "quant.sf",
                          recursive=T, full.names = T)

names(quant_files) <- sapply(quant_files, function(x) {
  
  dirs <- unlist(strsplit(dirname(x), "\\/"))
  
  return(gsub("quant", "", last(dirs)))
  
})

# get tx2gene
tx2gene <- read.csv("~/Documents/projects/coutinholab/flyseq/Drosophila_melanogaster.BDGP6.54.transcript2gene.csv")

# read in quant files
trans_txi <- tximport(quant_files, type="salmon", txOut = T,
                tx2gene = tx2gene[,c("transcript_id","gene_id")])


trans_tpm <- trans_txi$abundance
trans_counts <- trans_txi$counts

# gene counts

gene_txi <- tximport(quant_files, type="salmon", txOut = F,
                      tx2gene = tx2gene[,c("transcript_id","gene_id")])


gene_tpm <- gene_txi$abundance
gene_counts <- gene_txi$counts

# plot out orion TPM scores

orion_transcripts <- tx2gene[tx2gene$gene_symbol == "orion",]$transcript_id

orion_tpm <- trans_tpm[orion_transcripts,]
orion_counts <- trans_counts[orion_transcripts,]

orion_isoform_fraction <- orion_tpm[orion_transcripts[1],] / (orion_tpm[orion_transcripts[1],] +
                                                                orion_tpm[orion_transcripts[2],])

orion_tpm_long <- melt(orion_tpm)
colnames(orion_tpm_long) <- c("transcript_id","sample","tpm")

orion_counts_long <- melt(orion_counts)
colnames(orion_counts_long) <- c("transcript_id","sample","count")

orion_tpm_long$condition <- gsub("[0-9]+", "", orion_tpm_long$sample)

ggplot(orion_tpm_long,
       aes(x=condition,
           y=tpm)) +
  facet_wrap(~ transcript_id, ncol=2) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1) +
  geom_text_repel(aes(label=sample)) +
  theme_bw() +
  labs(x=NULL, y="TPM")
ggsave(paste0(out_dir, "orion_tpm_comp.png"), width=7, height=5)

orion_if_long <- melt(orion_isoform_fraction)
orion_if_long$sample <- rownames(orion_if_long)
orion_if_long$condition <- gsub("[0-9]+", "", orion_if_long$sample)

ggplot(orion_if_long,
       aes(x=condition,
           y=value)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter() +
  theme_bw() +
  geom_hline(yintercept = 0.5, linetype=2) +
  ylim(0, 1) +
  labs(x=NULL, y=paste0(orion_transcripts[1]," fraction"))
ggsave(paste0(out_dir, "orion_isoform_fraction.png"), width=4, height=5)

# do a differential expression analysis



fit <- betareg(value ~ condition, data=orion_if_long)
summary(fit)

# save to excel file
write.xlsx(list(tpm=orion_tpm_long,
     orionb_fraction=orion_if_long),
     paste0(out_dir, "orion_isoform_expression.xlsx"),
     colWidths="auto")

# make z scores for trans TPMs

trans_tpm_z <- scale(trans_tpm)

colMeans(trans_tpm)

orion_tpm_z <- trans_tpm_z[orion_transcripts,]


# code from cluade to test for lower transcript being above background



library(tidyverse)

tx_ids <- c("FBtr0071130", "FBtr0071129")      # high and low transcripts
gene   <- "FBgn0027280"                 # their gene ID (as it appears in rownames(gene_counts))

samples <- c("ECon1","ECon2","ECon3")

# Summary table
summ <- purrr::map_dfr(tx_ids, function(id) {
  tibble(
    transcript = id,
    sample     = samples,
    counts     = trans_counts[id, samples],
    gene_counts = gene_counts[gene, samples],
    tpm        = trans_tpm[id, samples],
    gene_tpm   = gene_tpm[gene, samples],
    prop_counts = trans_counts[id, samples] / gene_counts[gene, samples],
#    prop_tpm = trans_tpm[id,samples] / gene_tpm[gene,samples],
    # percentile among transcripts with TPM > 0 in that sample
    pctile = sapply(samples, function(s) {
      x <- trans_tpm[, s]; x <- x[x > 0]
      mean(x <= trans_tpm[id, s]) * 100
    })
  )
})

summ <- bind_rows(lapply(tx_ids, function(id) {
  
  data.frame(transcript = id,
  sample     = samples,
  counts     = trans_counts[id, samples],
  gene_counts = gene_counts[gene, samples],
  proportion_counts = trans_counts[id, samples] / gene_counts[gene, samples],
  tpm        = trans_tpm[id, samples],
  gene_tpm   = gene_tpm[gene, samples],
  proportion_tpm = trans_tpm[id,samples] / gene_tpm[gene,samples],
  expression_percentile = sapply(samples, function(s) {
    x <- trans_tpm[, s]; x <- x[x > 0]
    mean(x <= trans_tpm[id, s]) * 100
  }))
}))

write.xlsx(summ, paste0(out_dir, "orion_isoform_expression_stats.xlsx"),
           colWidths="auto")


# Pass/fail per criterion
summ %>%
  group_by(transcript) %>%
  summarise(
    n_counts_ge10 = sum(counts >= 10),
    n_tpm_ge1     = sum(tpm >= 1),
    n_prop_ge5pct = sum(prop_counts >= 0.05),
    median_counts = median(counts),
    median_prop   = median(prop_counts),
    median_pctile = median(pctile)
  )

# Per-sample fold change, high vs. low
summ %>%
  select(transcript, sample, tpm) %>%
  pivot_wider(names_from = transcript, values_from = tpm) %>%
  mutate(log2FC = log2((ISO_A + 0.01) / (ISO_B + 0.01)))

# Figures

# 1. Genome-wide context: density of expressed transcripts with your two marked
long_tpm <- as_tibble(trans_tpm[,samples], rownames = "tx") %>%
  pivot_longer(-tx, names_to = "sample", values_to = "tpm") %>%
  filter(tpm > 0)



marks <- summ %>% mutate(x = log2(tpm + 1))

ggplot(long_tpm, aes(log2(tpm + 1))) +
  geom_density(fill = "grey85") +
  geom_vline(data = marks, aes(xintercept = x, color = transcript), linetype = 2) +
  geom_vline(xintercept = 1, color = "grey40") +   # TPM = 1
  facet_wrap(~sample) + theme_bw()
ggsave(paste0(out_dir, "expression_density_plots.png"), width=7, height=4)


# 2. Paired expression
ggplot(summ, aes(transcript, log2(tpm + 1), group = sample)) +
  geom_line(color = "grey60") + geom_point(size = 3) +
  geom_hline(yintercept = 1, linetype = "dashed") + theme_bw()

# 3. Read support (log scale, threshold at 10)
ggplot(summ, aes(sample, counts, fill = transcript)) +
  geom_col(position = "dodge") + geom_hline(yintercept = 10, linetype = "dashed") +
  scale_y_log10() + theme_bw()



