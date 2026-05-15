# Load required packages
library(patchwork)
library(dplyr)
library(igraph)
library(Hmisc)
library(textshape)
library(tidyr)
library(tibble)
library(stringr)
library(tidyverse)
library(phyloseq)
library(SpiecEasi)
library(Matrix)
library(RColorBrewer)
library(tidygraph)
library(intergraph)
library(sna)
library(rnetcarto)
library(FSA)
library(hillR)


### Construct shapes for figures downstream ###

# Shape functions
MyDiamond <- function(coords, v=NULL, params) {
  vertex.color <- params("vertex", "color")
  if (length(vertex.color) != 1 && !is.null(v)) {
    vertex.color <- vertex.color[v]
  }
  vertex.frame.color <- params("vertex", "frame.color")
  if (length(vertex.frame.color) != 1 && !is.null(v)) {
    vertex.frame.color <- vertex.frame.color[v]
  }
  vertex.size <- 1/200 * params("vertex", "size")
  if (length(vertex.size) != 1 && !is.null(v)) {
    vertex.size <- vertex.size[v]
  }
  
  symbols(x=coords[,1], y=coords[,2], bg=vertex.color, fg=vertex.frame.color,
          stars=cbind(vertex.size, vertex.size, vertex.size, vertex.size),
          add=TRUE, inches=FALSE)
}
add_shape("diamond", clip=shapes("circle")$clip,
          plot=MyDiamond, parameters=list(vertex.frame.color="white",
                                          vertex.frame.width=1))

mytriangle <- function(coords, v=NULL, params) {
  vertex.color <- params("vertex", "color")
  if (length(vertex.color) != 1 && !is.null(v)) {
    vertex.color <- vertex.color[v]
  }
  vertex.size <- 1/200 * params("vertex", "size")
  if (length(vertex.size) != 1 && !is.null(v)) {
    vertex.size <- vertex.size[v]
  }
  
  symbols(x=coords[,1], y=coords[,2], bg=vertex.color,
          stars=cbind(vertex.size, vertex.size, vertex.size),
          add=TRUE, inches=FALSE)
}
add_shape("triangle", clip=shapes("circle")$clip,
          plot=mytriangle)


## Importing Data
# Define community table and map file
# Tell R where to find you metadata file
map_name<-"mappingfile.csv"
# Tell R where to find your community data file
table_name<-"alldomains_comm_table.csv" ##Change for each community you want to analyze

# Import community table
otutablewt <- read.csv(file=table_name, comment.char="", header=T, row.names=1, stringsAsFactors=T, check.names=FALSE)
dim(otutablewt)
# Seperate out sample counts from any other metadata in the table
unorder.otutable<-otutablewt[,1:35]
# Sort the columns by alphanumeric sorting
otutable<-unorder.otutable[,order(colnames(unorder.otutable))]

# Import map file
unorder.map<-read.csv(file=map_name, header=T, comment.char="", , row.names=1, stringsAsFactors=T, check.names=FALSE)
# Sort the rows by alphanumeric sorting
map<-unorder.map[order(rownames(unorder.map)),]
# subset map for only samples found in the community table
sub.map<-subset(map, rownames(map) %in% colnames(otutable))

# Import taxonomy data
taxonomies<-read.csv("alldomains_tax_table.csv", row.names = 1, header = T)

# Confirm symmetry of metadata and community tables
rownames(sub.map) == colnames(otutable)


## Subset tables for target samples
# Targeting Canada glacier samples here
can.map<-subset(sub.map, sub.map$SampleOrigin == "Canada Glacier" | sub.map$SampleOrigin == "Lab")
can.table<-subset(otutable, select = colnames(otutable) %in% rownames(can.map))

# Set Variables for PHYLOSEQ Import
asv_table <- can.table
mappingfile <- can.map
taxa_table<-taxonomies
metadata<-mappingfile

# Convert community count table to relative abundance
sp_table<-prop.table(as.matrix(asv_table), 2)
Species<-as.data.frame(rownames(sp_table))
sp_ratio<-cbind(Species,sp_table)
colnames(sp_ratio)[1]<-"species"

# Check symmetry
rownames(taxonomies) == (sp_ratio[,1])
rownames(metadata) == colnames(sp_ratio[,2:ncol(sp_ratio)])


## Subset Tables by Treatment
# Metadata
bulk.ctrl.map<-mappingfile[mappingfile$Specific.Treatment == "Bulk" | mappingfile$Specific.Treatment == "Canada Control",]
bulk.N.map<-mappingfile[mappingfile$Specific.Treatment == "Bulk" | mappingfile$Specific.Treatment == "N",]
bulk.P.map<-mappingfile[mappingfile$Specific.Treatment == "Bulk" | mappingfile$Specific.Treatment == "P",]
bulk.NP.map<-mappingfile[mappingfile$Specific.Treatment == "Bulk" | mappingfile$Specific.Treatment == "NP",]
bulk.map<-mappingfile[mappingfile$Specific.Treatment == "Bulk",]
ctrl.map<-mappingfile[mappingfile$Specific.Treatment == "Canada Control",]
N.map<-mappingfile[mappingfile$Specific.Treatment == "N",]
P.map<-mappingfile[mappingfile$Specific.Treatment == "P",]
NP.map<-mappingfile[mappingfile$Specific.Treatment == "NP",]

# Community Tables
bulk.ctrl.table<-asv_table[,colnames(asv_table) %in% rownames(bulk.ctrl.map)]
bulk.N.table<-asv_table[,colnames(asv_table) %in% rownames(bulk.N.map)]
bulk.P.table<-asv_table[,colnames(asv_table) %in% rownames(bulk.P.map)]
bulk.NP.table<-asv_table[,colnames(asv_table) %in% rownames(bulk.NP.map)]
bulk.table<-asv_table[,colnames(asv_table) %in% rownames(bulk.map)]
ctrl.table<-asv_table[,colnames(asv_table) %in% rownames(ctrl.map)]
N.table<-asv_table[,colnames(asv_table) %in% rownames(N.map)]
P.table<-asv_table[,colnames(asv_table) %in% rownames(P.map)]
NP.table<-asv_table[,colnames(asv_table) %in% rownames(NP.map)]

# Filter empty taxa rows left over after splitting tables
bulk.table<-bulk.table[rowSums(bulk.table) > 0,]
ctrl.table<-ctrl.table[rowSums(ctrl.table) > 0,]
N.table<-N.table[rowSums(N.table) > 0,]
P.table<-P.table[rowSums(P.table) > 0,]
NP.table<-NP.table[rowSums(NP.table) > 0,]


## Prepare data for cross domain analysis
# Create domain level subsets
tax<-as.matrix(taxa_table$domain)
rownames(tax)<-rownames(taxa_table)
bac.tax<-subset(tax, tax == "Bacteria")
euk.tax<-subset(tax, tax == "Eukaryota")
fun.tax<-subset(tax, tax == "Fungi")
meta.tax<-subset(tax, tax == "Metazoa")

####################################################################################################
####  PHYLOSEQ FORMATTING ####
## Build PHYLOSEQ Objects for Each Domain
# Subset treatment tables by taxonomic domains
# Change input table based on target treatment
ctrl.bac.table<-subset(ctrl.table, rownames(ctrl.table) %in% rownames(bac.tax))
ctrl.euk.table<-subset(ctrl.table, rownames(ctrl.table) %in% rownames(euk.tax))
ctrl.fun.table<-subset(ctrl.table, rownames(ctrl.table) %in% rownames(fun.tax))
ctrl.meta.table<-subset(ctrl.table, rownames(ctrl.table) %in% rownames(meta.tax))

### BACTERIA ###
# Set input tables for downstream
input_asv_table<-bulk.bac.table # change table by target domain and treatment
input_metadata<-bulk.map # change map by target treatment

# Set cutoffs and filter
min.prevalence=4
incidence=input_asv_table
incidence[incidence>0]=1
asv_table_filtered <- input_asv_table[which(rowSums(incidence)>=min.prevalence),] ### end of prevalence filtering
taxa_table_filtered <- as.data.frame(taxa_table[rownames(taxa_table) %in% rownames(asv_table_filtered),])

# Basic variable definitions
otumat <-asv_table_filtered
taxmat <- taxa_table_filtered
sampledata <- input_metadata

colnames(otumat) == rownames(sampledata)

# Phyloseq variable definitions
OTU = otu_table(otumat, taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(taxmat))
MAP = sample_data(sampledata)
# Build phyloseq objects
bulk.bac.physeq = phyloseq(OTU, TAX, MAP)


### EUKARYOTA ###
# Set input tables for downstream
input_asv_table<-bulk.euk.table # change table by target domain and treatment
input_metadata<-bulk.map # change map by target treatment

# Set cutoffs and filter
min.prevalence=4
incidence=input_asv_table
incidence[incidence>0]=1
asv_table_filtered <- input_asv_table[which(rowSums(incidence)>=min.prevalence),] ### end of prevalence filtering
taxa_table_filtered <- as.data.frame(taxa_table[rownames(taxa_table) %in% rownames(asv_table_filtered),])

# Basic variable definitions
otumat <-asv_table_filtered
taxmat <- taxa_table_filtered
sampledata <- input_metadata

colnames(otumat) == rownames(sampledata)

# Phyloseq variable definitions
OTU = otu_table(otumat, taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(taxmat))
MAP = sample_data(sampledata)
# Build phyloseq objects
bulk.euk.physeq = phyloseq(OTU, TAX, MAP)


### FUNGI ###
# Set input tables for downstream
input_asv_table<-bulk.fun.table # change table by target domain and treatment
input_metadata<-bulk.map # change map by target treatment

# Set cutoffs and filter
min.prevalence=4
incidence=input_asv_table
incidence[incidence>0]=1
asv_table_filtered <- input_asv_table[which(rowSums(incidence)>=min.prevalence),] ### end of prevalence filtering
taxa_table_filtered <- as.data.frame(taxa_table[rownames(taxa_table) %in% rownames(asv_table_filtered),])

# Basic variable definitions
otumat <-asv_table_filtered
taxmat <- taxa_table_filtered
sampledata <- input_metadata

colnames(otumat) == rownames(sampledata)

# Phyloseq variable definitions
OTU = otu_table(otumat, taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(taxmat))
MAP = sample_data(sampledata)
# Build phyloseq objects
bulk.fun.physeq = phyloseq(OTU, TAX, MAP)


### METAZOA ###
# Set input tables for downstream
input_asv_table<-bulk.meta.table # change table by target domain and treatment
input_metadata<-bulk.map # change map by target treatment

# Set cutoffs and filter
min.prevalence=4
incidence=input_asv_table
incidence[incidence>0]=1
asv_table_filtered <- input_asv_table[which(rowSums(incidence)>=min.prevalence),] ### end of prevalence filtering
taxa_table_filtered <- as.data.frame(taxa_table[rownames(taxa_table) %in% rownames(asv_table_filtered),])

# Basic variable definitions
otumat <-asv_table_filtered
taxmat <- taxa_table_filtered
sampledata <- input_metadata

colnames(otumat) == rownames(sampledata)

# Phyloseq variable definitions
OTU = otu_table(otumat, taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(taxmat))
MAP = sample_data(sampledata)
# Build phyloseq objects
bulk.meta.physeq = phyloseq(OTU, TAX, MAP)

## RUN THE  MODEL ##
se.mb.bulk.split <- spiec.easi(list(bulk.bac.physeq, bulk.euk.physeq,bulk.fun.physeq,bulk.meta.physeq), method='mb', nlambda=40,
              lambda.min.ratio=1e-2, pulsar.params = list(thresh = 0.05, rep.num = 50)) # change inputs based on treatment

## CREATE BASE NETWORK
net <- adj2igraph(getRefit(se.mb.bulk.split),vertex.attr=list(name=taxa_names(physeq))) # change input by treatment

## Edges
sebeta <- symBeta(getOptBeta(se.mb.bulk.split), mode='maxabs') # change input by treatment
elist.mb <- summary(sebeta)

## Create igraph objects
ig.mb     <- adj2igraph(getRefit(se.mb.bulk.split)) # change input by treatment

## set size of vertex proportional to clr-mean
vsize    <- rowMeans(clr(as.matrix(t(otumat)), 1))+6
am.coord <- layout_with_fr(ig.mb)

## Degree distributions
dd.mb     <- degree_distribution(ig.mb)

## Calculate and attach edge weights to the network object
# Change edge weights to calculated weights based on chosen model 
E(net)$weight<-elist.mb$x 
# Attach colors for edge weights to the network based on postive/negative
E(net)[weight > 0]$colr <- "blue" # positive blue
E(net)[weight < 0]$colr <- "red"  # negative red
edge_attr(net)

## Attach taxonomy to network object
# Confer to network
V(net)$domain = as.character(taxmat$domain)
V(net)$phylum = as.character(taxmat$phylum)
V(net)$class = as.character(taxmat$class)
V(net)$order = as.character(taxmat$order)
V(net)$family = as.character(taxmat$family)
V(net)$genus = as.character(taxmat$genus)
V(net)$species = as.character(taxmat$species)
V(net)$tax = as.character(taxmat$tax)

# Make factor
taxmat_factor<-taxmat
taxmat_factor$domain <- as.factor(taxmat$domain)
taxmat_factor$phylum <- as.factor(taxmat$phylum)
taxmat_factor$class <- as.factor(taxmat$class)
taxmat_factor$order <- as.factor(taxmat$order)
taxmat_factor$family <- as.factor(taxmat$family)
taxmat_factor$genus <- as.factor(taxmat$genus)
taxmat_factor$species <- as.factor(taxmat$species)
taxmat_factor$tax <- as.factor(taxmat$tax)

## Assign a taxonomy attribute to mutate later into colors
V(net)$taxonomy = as.character(taxmat$phylum) # change taxonomic rank to change the phylogenetic depth depending at which you want to assign colors


## Modifying and attaching attributes to the network
# seperating sign and weight value for easier gephi loading
ws<-E(net)$weight
abs.ws<-abs(ws)
sign.ws<-sapply(ws,sign)
# Attach to net object
E(net)$weight<-abs.ws
E(net)$sign<-sign.ws

## Attach shapes to taxa
domains <- as.matrix(V(net)$domain)
rownames(domains)<- V(net)$name
# Vertex shape by role
role <- domains
v.names <- data.frame(name = V(net)$name)
v.names.ni <- v.names %>%

v.names <- data.frame(name = V(net)$name)
v.names.ni <- v.names %>%
  filter(!(name %in% rownames(role))) %>%
  mutate(module = NA,
         connectivity = NA,
         participation = NA,
         role = NA)
role <- rbind(role, v.names.ni) %>%
  mutate(role = as.factor(role)) %>%
  droplevels() %>%
  mutate(shape = recode_factor(role,
                               "Eukaryota" = "diamond",
                               "Bacteria" = "circle",
                               "Fungi" = "square",
                               "Metazoa" = "triangle")) %>%
  mutate(shape = as.character(shape)) %>%
  mutate(shape = replace_na(shape, "circle"))
#vertex_attr(net)
V(net)$shape <- role$shape

## Attach asv averages and relative abundances 
verts<-V(net)$name

# ASV count averages
# set ASV table based on treatment to determine abundances for treatment
table<-bulk.table # change based on treatment
asv_avgs <- rowSums(table[rownames(table) %in% verts,])/length(colnames(table))
V(net)$asv_avgs = asv_avgs

# ASV percent abundance averages
prop.table<-(prop.table(as.matrix(table), 2)*100)
asv_relabund_avgs<-rowSums(prop.table[rownames(prop.table) %in% verts,])/length(colnames(prop.table))
V(net)$asv_relabund_avgs = asv_relabund_avgs

# Reassign network data object to a specifically named object
bulk.net<-net # change for each treatment
####################################################################################################

## Set Coloring and Legends for each network
# Import custom color hexcodes
# This is a two column table consisting of phylums and hexcodes
# change the taxonomic depth you annotate hexcodes by to color by higher taxonomic resolutions.
fullphylumcolors<-read.csv("phylum_colors.csv", header = T, row.names = 1)

# check that all taxonomies in the networks are represented in the colors table
all_identical(V(bulk.net)$taxonomy %in% rownames(fullphylumcolors))
all_identical(V(ctrl.net)$taxonomy %in% rownames(fullphylumcolors))
all_identical(V(N.net)$taxonomy %in% rownames(fullphylumcolors))
all_identical(V(P.net)$taxonomy %in% rownames(fullphylumcolors))
all_identical(V(NP.net)$taxonomy %in% rownames(fullphylumcolors))

# create boolian vector of which taxa from the uploaded colors table are in each network
bulk.legbool<-rownames(fullphylumcolors) %in% V(bulk.net)$taxonomy
ctrl.legbool<-rownames(fullphylumcolors) %in% V(ctrl.net)$taxonomy
N.legbool<-rownames(fullphylumcolors) %in% V(N.net)$taxonomy
P.legbool<-rownames(fullphylumcolors) %in% V(P.net)$taxonomy
NP.legbool<-rownames(fullphylumcolors) %in% V(NP.net)$taxonomy

# create table out of results
legbool<-cbind(bulk.legbool,ctrl.legbool,N.legbool,P.legbool,NP.legbool)
rownames(legbool)<-rownames(fullphylumcolors)

# check if any taxa are absent from all networks
for (i in 1:nrow(legbool)) {
result<-all(legbool[i,] == FALSE)
	if (result == "TRUE") {
	print(rownames(legbool)[i])
	}
}
# output should be empty


######################################## ITERATE THROUGH TREATMENTS #############################################
############################################# START LOOP HERE ###################################################
# Set table you want to assign colors to
net<-bulk.net # change for each treatment
table<-bulk.table

## Assigning colors to taxonomy
# Identifying network taxonomies
n <- length(levels(as.factor(V(net)$taxonomy)))
levels(as.factor(V(net)$taxonomy)) 
# Use this for either automated coloration or to pick custom colors for Subsetting colors from custom color lists
full.taxonomy<-as.matrix(tax_table(allsamples.physeq)[,2])
rownames(fullphylumcolors) %in% full.taxonomy
net.taxonomy<-V(net)$taxonomy
tmp.phylumcolors<-subset(fullphylumcolors, rownames(fullphylumcolors) %in% net.taxonomy)

# recode taxonomy string to colors using subsetted lookup table
df <- tibble(taxonomy = net.taxonomy)
lookup<-tibble(old = rownames(tmp.phylumcolors), new = tmp.phylumcolors$Hexcode)
df <- 
	df |>
	mutate(color = recode_factor(taxonomy, !!!deframe(lookup)))
df$color
# Attach to graph object
V(net)$colr<-as.character(df$color)

# Reassign updated network to treatment based data object
bulk.net<-net # change based on treatment
############################################# END LOOP HERE ###################################################
###############################################################################################################

# Alternatively automatically assign colors 
# Find all levels and determine number of colors needed
tmp.levels<-levels(sort(factor(V(bulk.net)$taxonomy)))
n<-length(tmp.levels)
n

# Create a matrix with the network taxonomies that you match colors to
tax <- data.frame(V(bulk.net)$taxonomy)
colnames(tax)<-"taxonomy"
# Create colors
# change number of colors to produce
colrs <- colorRampPalette(brewer.pal(12, "Paired"))(n) # expanded Rcolorbrewer paired palette
# Assign colors to taxonomic labels
# Use the alphabetically sorted levels to create the following list
levels(sort(factor(V(bulk.net)$taxonomy)))
# Assign colors
tax$color <- recode_factor(tax$color,
	"Acidobacteriota" = colrs[1],
	"Actinobacteriota" = colrs[2],
	"Amoebozoa" = colrs[3],
	"Armatimonadota" = colrs[4],
	"Ascomycota" = colrs[5],
	"Bacteroidota" = colrs[6],
	"Bigyra" = colrs[7],
	"Blastocladiomycota" = colrs[8],
	"Cercozoa" = colrs[9],
	"Chloroflexi" = colrs[10],
	"Chlorophyta" = colrs[11],
	"Choanozoa" = colrs[12],
	"Chytridiomycota" = colrs[13],
	"Ciliophora" = colrs[14],
	"Cyanobacteria" = colrs[15],
	"Deinococcota" = colrs[16],
	"Euglenozoa" = colrs[17],
	"Firmicutes" = colrs[18],
	"Gemmatimonadota" = colrs[19],
	"Glomeromycota" = colrs[20],
	"Heliozoa" = colrs[21],
	"Heterokontophyta" = colrs[22],
	"Ochrophyta" = colrs[23],
	"Oomycota" = colrs[24],
	"Planctomycetota" = colrs[25],
	"Platyhelminthes" = colrs[26],
	"Proteobacteria" = colrs[27],
	"Rotifera" = colrs[28],
	"Sulcozoa" = colrs[29],
	"Tardigrada" = colrs[30],
	"Verrucomicrobiota" = colrs[31])
V(net)$color <- as.character(tax$color)

## Format Legend Information and Prep for Plotting
# check that all taxonomies in the networks are represented in the colors table
all_identical(V(bulk.net_filt)$taxonomy %in% rownames(fullphylumcolors))
all_identical(V(ctrl.net_filt)$taxonomy %in% rownames(fullphylumcolors))
all_identical(V(N.net_filt)$taxonomy %in% rownames(fullphylumcolors))
all_identical(V(P.net_filt)$taxonomy %in% rownames(fullphylumcolors))
all_identical(V(NP.net_filt)$taxonomy %in% rownames(fullphylumcolors))

# create boolian vector of which taxa from the uploaded colors table are in each network
bulk.legbool<-rownames(fullphylumcolors) %in% V(bulk.net_filt)$taxonomy
ctrl.legbool<-rownames(fullphylumcolors) %in% V(ctrl.net_filt)$taxonomy
N.legbool<-rownames(fullphylumcolors) %in% V(N.net_filt)$taxonomy
P.legbool<-rownames(fullphylumcolors) %in% V(P.net_filt)$taxonomy
NP.legbool<-rownames(fullphylumcolors) %in% V(NP.net_filt)$taxonomy

# create table out of results
legbool<-cbind(bulk.legbool,ctrl.legbool,N.legbool,P.legbool,NP.legbool)
rownames(legbool)<-rownames(fullphylumcolors)

# check if any taxa are absent from all networks
taxatofilt<-data.frame()
for (i in 1:nrow(legbool)) {
result<-all(legbool[i,] == FALSE)
	if (result == "TRUE") {
	taxatofilt<-rbind(taxatofilt,rownames(legbool)[i])
	}
}

## Filter legend info and colors based on present taxa accross all treatments
fullphylumcolors.filt<- subset(fullphylumcolors, !(rownames(fullphylumcolors) %in% taxatofilt[,1]))
#fullphylumcolors.filt<-fullphylumcolors # use if dont want any filter
legend_taxa<-rownames(fullphylumcolors.filt)


## Graph the network ##
# Set the betwork you want to graph
graph_net<-bulk.net_filt # change based on treatment

## Adjust degree and edge sizes for optimal visualization
deg <- igraph::degree(graph_net, mode="all")
deg.sizes<-deg*2 # change based on size of network
edge.sizes<-E(graph_net)$weight*2
edge.color<-E(graph_net)$sign
relabunds<-V(graph_net)$asv_relabund_avgs

taxonomy<-rownames(fullphylumcolors.filt)
colrs<-fullphylumcolors.filt$Hexcode

# Extract graph taxonomy from treatment specific overlaps
graph_taxa<-unique(V(graph_net)$phylum)
fullphylumcolors.filt$trt_spec_bool<-taxonomy %in% graph_taxa

# Set text colors for present and missing taxa
missing.txt_hex<-"#BABABA"
std.txt_hex<-"#000000"
for (i in 1:nrow(fullphylumcolors.filt)){
	if (fullphylumcolors.filt$trt_spec_bool[i] == TRUE){
	fullphylumcolors.filt$txt_col[i] <- std.txt_hex
	} else { fullphylumcolors.filt$txt_col[i] <- missing.txt_hex }
}
text_color<-fullphylumcolors.filt$txt_col


## Plot the Network
pdf("bulk_alldomains_byDeg_network.pdf")
par(mar = c(3,8,1,0), xpd = TRUE) # bottom, left, top, right
plot(graph_net,
     vertex.color = V(graph_net)$colr,
     vertex.size = deg.sizes,
#     vertex.size = relabunds,
     vertex.shape = V(graph_net)$shape,
     vertex.frame.color = "black",
     vertex.label = NA, 
     edge.curved = 0.2,
     edge.width = edge.sizes,
     edge.color = E(graph_net)$colr,
	 layout = layout_in_circle(graph_net, order = order(V(graph_net)$phylum)))
legend(-1.75,1.32, legend=legend_taxa, 
	 fill=colrs, text.col = text_color, title = "Phyla", title.adj = 0.2,
	 pch=15, cex=0.8, box.lwd = 0, box.lty=0, border = "black") # Add labels, colors, and point shape for each category you want to plot
legend(x = -1.7, y = -1.1, c("Positive", "Negative"), lwd = 2,
       col = c("blue", "red"), cex = 0.8, bty = "n", ncol = 1, 
       title = "Association", title.adj = 0.4)
legend(x = -1.15, y = 1.32, c("Bacteria", "Eukaryota", "Fungi","Metazoa"), pch = c(16, 18, 15, 17), 
       col = "black", pt.cex = 1.5, cex = 0.8, bty = "n", ncol = 1, 
       title = "Domain", title.adj = 0.3)
title(main = "All Domains - Bulk Samples", adj = 0.5, line = -1, cex.main = 1.25)
dev.off()

###############################################################################################################################################


### Network Metrics ###
## Rename network objects to avoid corrupting loaded data ##
bulk.graph<-bulk.net
ctrl.graph<-ctrl.net
N.graph<-N.net
P.graph<-P.net
NP.graph<-NP.net


## Subset networks ##
bac.bulk.graph<-delete_vertices(bulk.graph, V(bulk.graph)[V(bulk.graph)$domain %in% c("Eukaryota","Fungi","Metazoa")])
bac.ctrl.graph<-delete_vertices(ctrl.graph, V(ctrl.graph)[V(ctrl.graph)$domain %in% c("Eukaryota","Fungi","Metazoa")])
bac.N.graph<-delete_vertices(N.graph, V(N.graph)[V(N.graph)$domain %in% c("Eukaryota","Fungi","Metazoa")])
bac.P.graph<-delete_vertices(P.graph, V(P.graph)[V(P.graph)$domain %in% c("Eukaryota","Fungi","Metazoa")])
bac.NP.graph<-delete_vertices(NP.graph, V(NP.graph)[V(NP.graph)$domain %in% c("Eukaryota","Fungi","Metazoa")])

euk.bulk.graph<-delete_vertices(bulk.graph, V(bulk.graph)[V(bulk.graph)$domain %in% c("Bacteria","Fungi","Metazoa")])
euk.ctrl.graph<-delete_vertices(ctrl.graph, V(ctrl.graph)[V(ctrl.graph)$domain %in% c("Bacteria","Fungi","Metazoa")])
euk.N.graph<-delete_vertices(N.graph, V(N.graph)[V(N.graph)$domain %in% c("Bacteria","Fungi","Metazoa")])
euk.P.graph<-delete_vertices(P.graph, V(P.graph)[V(P.graph)$domain %in% c("Bacteria","Fungi","Metazoa")])
euk.NP.graph<-delete_vertices(NP.graph, V(NP.graph)[V(NP.graph)$domain %in% c("Bacteria","Fungi","Metazoa")])

fun.bulk.graph<-delete_vertices(bulk.graph, V(bulk.graph)[V(bulk.graph)$domain %in% c("Bacteria","Eukaryota","Metazoa")])
fun.ctrl.graph<-delete_vertices(ctrl.graph, V(ctrl.graph)[V(ctrl.graph)$domain %in% c("Bacteria","Eukaryota","Metazoa")])
fun.N.graph<-delete_vertices(N.graph, V(N.graph)[V(N.graph)$domain %in% c("Bacteria","Eukaryota","Metazoa")])
fun.P.graph<-delete_vertices(P.graph, V(P.graph)[V(P.graph)$domain %in% c("Bacteria","Eukaryota","Metazoa")])
fun.NP.graph<-delete_vertices(NP.graph, V(NP.graph)[V(NP.graph)$domain %in% c("Bacteria","Eukaryota","Metazoa")])

meta.bulk.graph<-delete_vertices(bulk.graph, V(bulk.graph)[V(bulk.graph)$domain %in% c("Bacteria","Eukaryota","Fungi")])
meta.ctrl.graph<-delete_vertices(ctrl.graph, V(ctrl.graph)[V(ctrl.graph)$domain %in% c("Bacteria","Eukaryota","Fungi")])
meta.N.graph<-delete_vertices(N.graph, V(N.graph)[V(N.graph)$domain %in% c("Bacteria","Eukaryota","Fungi")])
meta.P.graph<-delete_vertices(P.graph, V(P.graph)[V(P.graph)$domain %in% c("Bacteria","Eukaryota","Fungi")])
meta.NP.graph<-delete_vertices(NP.graph, V(NP.graph)[V(NP.graph)$domain %in% c("Bacteria","Eukaryota","Fungi")])


graph<-bac.bulk.graph
bn_out<-cluster_edge_betweenness(graph, weights = E(graph)$weight)
eigncenter_out<-eigen_centrality(graph, weights = E(graph)$weight)

transitivity(graph)
max(bn_out$membership)
max(bn_out$modularity)
edge_density(graph)
sna::centralization(asNetwork(graph), degree, mode = "graph")
igraph::closeness(graph, mode = "all", normalized = T)
mean(igraph::betweenness(graph,v = V(graph),directed = FALSE,cutoff = -1))
mean(igraph::edge_betweenness(graph,e = E(graph),directed = FALSE,cutoff = -1))
eigncenter_out$value
centr_degree(graph, mode = "all")



# Check Modules
cluster_fast_greedy(graph)
walktrap.community(graph)
spinglass.community(graph)
cluster_leading_eigen(graph)
cluster_label_prop(graph)
cluster_louvain(graph)

nestedness(asv_table)
netcarto(rng_adj)



# Louvain clustering method
graph<-bac.bulk.graph
cluster_louvain(graph)

graph<-bac.ctrl.graph
cluster_louvain(graph)

graph<-bac.N.graph
cluster_louvain(graph)

graph<-bac.P.graph
cluster_louvain(graph)

graph<-bac.NP.graph
cluster_louvain(graph)


# Leiden clustering method
graph<-bac.bulk.graph
cluster_leiden(graph, weights = E(graph)$weight, resolution = 1, n_iterations = 999, objective_function = "modularity")

graph<-bac.ctrl.graph
cluster_leiden(graph, weights = E(graph)$weight, resolution = 1, n_iterations = 999, objective_function = "modularity")

graph<-bac.N.graph
cluster_leiden(graph, weights = E(graph)$weight, resolution = 1, n_iterations = 999, objective_function = "modularity")

graph<-bac.P.graph
cluster_leiden(graph, weights = E(graph)$weight, resolution = 1, n_iterations = 999, objective_function = "modularity")

graph<-bac.NP.graph
cluster_leiden(graph, weights = E(graph)$weight, resolution = 1, n_iterations = 999, objective_function = "modularity")



## Connectedness and Cohesion Stats ##
####################create necessary functions######################

#find the number of zeroes in a vector
zero <- function(vec){
  num.zero <- length(which(vec == 0))
  return(num.zero)
}

#create function that averages only negative values in a vector
neg.mean <- function(vector){
  neg.vals <- vector[which(vector < 0)]
  n.mean <- mean(neg.vals)
  if(length(neg.vals) == 0) n.mean <- 0
  return(n.mean)
}

#create function that averages only positive values in a vector
pos.mean <- function(vector){
  pos.vals <- vector[which(vector > 0)]
  p.mean <- mean(pos.vals)
  if(length(pos.vals) == 0) p.mean <- 0
  return(p.mean)
}

## Choose a persistence cutoff (min. fraction of taxon presence) for retaining taxa in the analysis
pers.cutoff <- 0.0


# Set inputs
table<-P.table
graph<-bulk.graph

# Format
E(graph)$true.weight<-E(graph)$weight * E(graph)$sign

# Calculate
edgelist<-as.matrix(graph, matrix.type = "edgelist")

#obs.exp.cors.mat<-edgelist
adj.mat<-as.matrix(graph, matrix.type = "adjacency", attr = "true.weight")



# Create observed correlation matrix
custom.cor.mat.sub <-adj.mat
obs.exp.cors.mat <- custom.cor.mat.sub
diag(obs.exp.cors.mat) <- 0


reldfun<-function(X){X/colsums.orig}
colsums.orig <- colSums(table)


connectedness.pos <- apply(obs.exp.cors.mat, 1, pos.mean)
connectedness.neg <- apply(obs.exp.cors.mat, 1, neg.mean)
zero.cutoff <- ceiling(pers.cutoff * dim(table)[1])
d <- table[ , apply(table, 2, zero) < (dim(table)[1]-zero.cutoff) ]
d <- d[colSums(d) > 0, ]
rel.d <- t(apply(d, 1, function(x) x/colsums.orig))

sub.pos.rel.d<-rel.d[rownames(rel.d) %in% names(connectedness.pos),]
sub.neg.rel.d<-rel.d[rownames(rel.d) %in% names(connectedness.neg),]

#mean.sub.pos.rel.d<-apply(sub.pos.rel.d, 1, mean)
#mean.sub.neg.rel.d<-apply(sub.neg.rel.d, 1, mean)

# Calculate cohesion by multiplying the relative abundance dataset by associated connectedness
#cohesion.pos <- as.matrix(mean.sub.pos.rel.d) * as.matrix(connectedness.pos)
#cohesion.neg <- as.matrix(mean.sub.neg.rel.d) * as.matrix(connectedness.neg)


cohesion.pos <- apply(sub.pos.rel.d,2,function(x) x*connectedness.pos)
mean(colSums(cohesion.pos))
cohesion.neg <- apply(sub.pos.rel.d,2,function(x) x*connectedness.neg)
mean(colSums(cohesion.neg))


####
#### Combine vectors into one list and print 
output <- list(connectedness.neg, connectedness.pos, cohesion.neg, cohesion.pos)
names(output) <- c("Negative Connectedness", "Positive Connectedness", "Negative Cohesion", "Positive Cohesion")

print(output)
