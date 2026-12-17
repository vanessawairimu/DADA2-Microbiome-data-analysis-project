### Restart Block ###


setwd("C:/Users/User/Desktop/YEMAACHI/DADA 2/DADA 2")
library(dada2)
library(phyloseq)
library(vegan)
library(ggplot2)
load("dada2_session.RData")
ps

# setwd points R at the right folder, use forward/ slashes
# load bring all five objects back


if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("dada2")
# url <- "https://mothur.s3.us-east-2.amazonaws.com/wiki/miseqsopdata.zip"
# download.file(url, destfile = "miseqsopdata.zip", mode = "wb")
# unzip("miseqsopdata.zip")
path <- "MiSeq_SOP"
list.files(path)
file.remove("miseqsopdata.zip")
options(timeout = 1800)
# download.file(url, destfile = "miseqsopdata.zip", mode = "wb")
file.size("miseqsopdata.zip")
# unzip("miseqsopdata.zip")
path <- "MiSeq_SOP"
list.files(path)


library(dada2)
readLines(file.path(path, "F3D0_S188_L001_R1_001.fastq"), n = 4)
fnFs <- sort(list.files(path, pattern = "_R1_001.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_R2_001.fastq", full.names = TRUE))
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
sample.names
plotQualityProfile(fnFs[1:2])
plotQualityProfile(fnRs[1:2])


# name the output files 

filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

# Run the filter 

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = c(240, 160),
                     maxN = 0, maxEE = c(2, 2), truncQ = 2,
                     rm.phix = TRUE, compress = TRUE,
                     multithread = FALSE)
head(out)

# Learn errors, denoise and merge pairs 
head(filtFs)

errF <- learnErrors(filtFs, multithread = FALSE)
errR <- learnErrors(filtRs, multithread = FALSE)

# check the error model 

plotErrors(errF, nominalQ = TRUE)

# Denoise each sample 

dadaFs <- dada(filtFs, err = errF, multithread = FALSE)
dadaRs <- dada(filtRs, err = errR, multithread = FALSE)
dadaFs[[1]]

# merge the forward and reverse reads 
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = TRUE)
head(mergers[[1]])

# the percentage that merged
sum(mergers[[1]]$abundance)
sum(mergers[[1]]$abundance) / out[1, "reads.out"] * 100

# sequence table, chimera removal and read tracking
length(mergers)

# Build the sequence table 
seqtab <- makeSequenceTable(mergers)
dim(seqtab)

# Check the sequence lengths
table(nchar(getSequences(seqtab)))
seqtab2 <- seqtab[, nchar(colnames(seqtab)) %in% 250:256]

# remove the chimeras 

seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = FALSE, verbose = TRUE) 

saveRDS(seqtab.nochim, "seqtab_nochim.rds")

list.files(pattern = "rds")

# removeBimeraDenovo checks each sequence to see whether it can be built from the left part of one more abundant sequence joined to the right part of another. If so, it’s a chimera and gets removed. "consensus" makes the decision across all samples together, not one sample at a time.

dim(seqtab.nochim)
sum(seqtab.nochim) / sum(seqtab)

# Track reads through out the whole pipeline 

getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN),
               sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR","merged", "nonchim")
rownames(track) <- sample.names
head(track)
dim(seqtab)
dim(seqtab.nochim)
sum(seqtab.nochim)

# step 1: get the missing number 

sum(seqtab)
sum(seqtab.nochim) / sum(seqtab)

# step 2 print the tracking table 
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN),
               sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR",
                     "merged", "nonchim")
rownames(track) <- sample.names
track_pct <- round(track[, "nonchim"] / track[, "input"] * 100, 1)
track_pct

# Assign taxonomy and check the mock sample 
dim(seqtab.nochim)

options(timeout = 1800)
# download.file("https://zenodo.org/records/4735821/files/RefSeq_16S_6-11-20_RDPv16_Genus.fa.gz?download=1", destfile = "RefSeq_RDP_Genus.fa.gz", mode = "wb")
# download.file("https://zenodo.org/records/4735821/files/RefSeq_16S_6-11-20_RDPv16_Species.fa.gz?download=1", destfile = "RefSeq_RDP_Species.fa.gz", mode = "wb")

taxa <- assignTaxonomy(seqtab.nochim, "RefSeq_RDP_Genus.fa.gz",
                       multithread = FALSE, tryRC = TRUE)
taxa <- addSpecies(taxa, "RefSeq_RDP_Species.fa.gz")
taxa.print <- taxa
rownames(taxa.print) <- NULL
head(taxa.print)
saveRDS(taxa, "taxa.rds")
list.files(pattern = "rds")

# from ASV tables to results
BiocManager::install("phyloseq")
library(phyloseq)

# phyloseq is a container that holds the count table, the taxonomy and the sample information together. That way, a filter or a subset on one is applied to all of them, and nothing gets out of step.

samples.out <- rownames(seqtab.nochim)
subject <- sapply(strsplit(samples.out, "D"), `[`, 1)
gender <- substr(subject, 1, 1)
subject <- substr(subject, 2, 999)
day <- as.integer(sapply(strsplit(samples.out, "D"), `[`, 2))

samdf <- data.frame(Subject = subject, Gender = gender, Day = day)
samdf$When <- "Early"
samdf$When[samdf$Day > 100] <- "Late"
rownames(samdf) <- samples.out
head(samdf)

# Build the phyloseq subject

ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows = FALSE),
               sample_data(samdf),
               tax_table(taxa))
ps <- prune_samples(sample_names(ps) != "Mock", ps)
ps

dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps
saveRDS(ps, "ps.rds")
list.files(pattern = "rds")

save(out, track, seqtab.nochim, taxa, ps, file = "dada2_session.RData")
file.exists("dada2_session.RData")
list.files("dada2_session.RData")

# plot alpha diversity , alpha diversity means how diverse a single sample is, the observed richness and Shannon index - combines richness and evenness. Simpson also combines richness and eveness. they usually move together and if they disagree the difference tells you something.

plot_richness(ps, x = "Day", measures = c("Shannon", "Simpson"), color = "When")

# Beta diversity - alpha diversity describes each sample on its own, beta diversity compares samples with each other,  it draws an ordination plot that shows which samples resemble each other and tests group differences with PERMANOVA which is the analysis behind Bray-curtis outcome (for the cyclomic study)

# Bray-Curtis is a core for how different two samples are 
# PERMANOVA puts a number and a p value on what you see.

m <- rbind(X = c(90, 5, 5), Y = c(20, 50, 30), Z = c(85, 10, 5))
vegan::vegdist(m / rowSums(m), method = "bray")
ps
ps <- readRDS("ps.rds")
exists("ps")

getwd()
list.files(pattern = "rds")
exists("ps")
exists("seqtab.nochim")
exists("taxa")
getwd()
file.exists("MiSeq_SOP")
ps

# convert to relative abundance 

ps.prop <- transform_sample_counts(ps, function(x) x / sum(x))

# Ordination plot, saved to a variable

ord <- ordinate(ps.prop, method = "PCoA", distance = "bray")
p <- plot_ordination(ps.prop, ord, color = "When") +
  geom_point(size = 3) +
  ggtitle("PCoA, Bray-Curtis")
p
ggsave("ordination_bray.png", p, width = 7, height = 5, dpi = 300)

# PERMANOVA
dist.bc <- phyloseq::distance(ps.prop, method = "bray")
sdf <- data.frame(sample_data(ps.prop))
adonis2(dist.bc ~ When, data = sdf, permutations = 999)

# Check the spread of the groups 
bd <- betadisper(dist.bc, sdf$When)
permutest(bd, permutations = 999)

# Bar plots and contaminants 
BiocManager::install("decontam")

# Relative adundance bar plot - shows which organism is in each samples and the coloured blocks are taxa as a share of that sample

# ASV - Amplicon sequnce variants 
# Step 1: Pick the 20 most abundant ASVs 
top20 <- names(sort(taxa_sums(ps), decreasing = TRUE))[1:20]

# Step 2: Convert to proportions and keep only those 

ps.top20 <- transform_sample_counts(ps, function(x) x / sum(x))
ps.top20 <- prune_taxa(top20, ps.top20)

# The order matters, converting to proportions first means the bars sho each taxon's share the whole sample, so the bars may not reach 100% because the rarer ASVs were dropped.

# Step 3: Plot and save 

p2 <- plot_bar(ps.top20, x = "Day", fill = "Family") +
  facet_wrap(~When, scales = "free_x")
p2
ggsave("barplot_family.png", p2, width = 9, height = 5, dpi = 300)

# Each color is a family.
# facet_wrap split the plot into Early and late 

## Differential abundance ##
# how the taxa differ between groups.

BiocManager::install("DESeq2")

library(phyloseq)
library(DESeq2)
library(ggplot2)
ps <- readRDS("ps.rds")
ps

# Step 1: Remove very rare ASVs
ps.f <- filter_taxa(ps, function(x) sum(x > 0) >= 3, TRUE)
ps.f

# Step 2: Turn the phyloseq object into a DESeq2 object 
dds <- phyloseq_to_deseq2(ps.f, ~ When)
#  when is the model; counts depend on the early/late group

# Step 3: Run the test
dds <- DESeq(dds, sfType = "poscounts")


# Step 4: Get the results 
res <- results(dds, contrast = c("When", "Late", "Early"), alpha = 0.05)
res <- res[order(res$padj), ]
summary(res)

# the contrast says 'late compared with early'

# step 5: Add names and look at the significant ones 
sigtab <- res[which(res$padj < 0.05), ]
sigtab <- cbind(as.data.frame(sigtab),
                as(tax_table(ps.f)[rownames(sigtab), ], "matrix"))
head(sigtab[, c("baseMean", "log2FoldChange", "padj", "Family", "Genus")])
write.csv(sigtab, "da_early_vs_late.csv")

