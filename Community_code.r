############################### Data Visualiztion #################################

# Before beginning, make sure the following packages are installed.
# Required packages
library(mobr)
library(AICcPermanova)
library(zCompositions)
library(coda.base)
library(compositions)
library(ape)
library(vegan)
library(corrplot)
library(fossil)
library(hillR)
library(evolqg)
library(phyloseq)
library(patchwork)
library(dplyr)
library(igraph)
library(Hmisc)
library(textshape)
library(tidyr)
library(tibble)
library(stringr)
library(tidyverse)
library(SpiecEasi)
library(Matrix)
library(RColorBrewer)
library(tidygraph)
library(intergraph)
library(sna)
library(rnetcarto)
library(FSA)
library(hillR)
library(emmeans)
library(reshape2)
library(ggplot2)

source("~/OneDrive - University of Florida/Rscripts/pairwise.adonis2.R")
source("~/OneDrive - University of Florida/Rscripts/pairwise.adonis.R")
source("~/OneDrive - University of Florida/Rscripts/plotFunctions.R")

# You can install packages using BiocManager, example:
#BiocManager::install("vegan")

#Importing Data
#Define community table and map file
# Tell R where to find you metadata file
map_name<-"mappingfile.csv"
# Tell R where to find your community data file
table_name<-"alldomains_comm_table.csv" ##Change for each community you want to analyze

#Import community table
otutablewt <- read.csv(file=table_name, comment.char="", header=T, row.names=1, stringsAsFactors=T, check.names=FALSE)
dim(otutablewt)
# Seperate out sample counts from any other metadata in the table
unorder.otutable<-otutablewt[,1:35]
# Sort the columns by alphanumeric sorting
otutable<-unorder.otutable[,order(colnames(unorder.otutable))]

#Import map file
unorder.map<-read.csv(file=map_name, header=T, comment.char="", , row.names=1, stringsAsFactors=T, check.names=FALSE)
# Sort the rows by alphanumeric sorting
map<-unorder.map[order(rownames(unorder.map)),]
# subset map for only samples found in the community table
sub.map<-subset(map, rownames(map) %in% colnames(otutable))

# Confirm symmetry of metadata and community tables
rownames(sub.map) == colnames(otutable)

# Import taxonomy info
raw.taxonomies<-read.csv("alldomains_tax_table.csv", header = T, row.names = 1)
otutable.taxonomies<-subset(raw.taxonomies, rownames(raw.taxonomies) %in% rownames(otutable))

## Split 16S and 18S data
bac.taxonomies<-otutable.taxonomies[otutable.taxonomies$domain == "Bacteria",]
euk.taxonomies<-otutable.taxonomies[otutable.taxonomies$domain == "Eukaryota",]
fun.taxonomies<-otutable.taxonomies[otutable.taxonomies$domain == "Fungi",]
meta.taxonomies<-otutable.taxonomies[otutable.taxonomies$domain == "Metazoa",]
nonbac.18S_taxonomies<-otutable.taxonomies[otutable.taxonomies$domain != "Bacteria",]

bac.otutable<-round(subset(otutable, rownames(otutable) %in% rownames(bac.taxonomies)))

nonbac.18S_otutable<-round(subset(otutable, rownames(otutable) %in% rownames(nonbac.18S_taxonomies)))

## Subset community table and magging file ##
can.map<-subset(sub.map, sub.map$SampleOrigin == "Canada Glacier" | sub.map$SampleOrigin == "Lab")
#can.table<-subset(otutable, select = colnames(otutable) %in% rownames(can.map))

# For individual organism groups
# Bacteria
bac.can.table<-subset(bac.otutable, select = colnames(bac.otutable) %in% rownames(can.map)) 
bac.can.tax<-subset(bac.taxonomies, rownames(bac.taxonomies) %in% rownames(bac.can.table)) 

# Non-Bacteria
nonbac.can.table<-subset(nonbac.18S_otutable, select = colnames(nonbac.18S_otutable) %in% rownames(can.map)) 
nonbac.can.tax<-subset(nonbac.18S_taxonomies, rownames(nonbac.18S_taxonomies) %in% rownames(nonbac.can.table)) 


## Subset 18S data table for each organism group of interest
# Microbial Eukaryotes
euk.can.tax<-subset(euk.taxonomies, rownames(euk.taxonomies) %in% rownames(nonbac.can.table))
euk.can.table<-subset(nonbac.can.table, rownames(nonbac.can.table) %in% rownames(euk.can.tax)) 

# Fungi
fun.can.tax<-subset(fun.taxonomies, rownames(fun.taxonomies) %in% rownames(nonbac.can.table)) 
fun.can.table<-subset(nonbac.can.table, rownames(nonbac.can.table) %in% rownames(fun.can.tax)) 

# Metazoa
meta.can.tax<-subset(meta.taxonomies, rownames(meta.taxonomies) %in% rownames(nonbac.can.table)) 
meta.can.table<-subset(nonbac.can.table, rownames(nonbac.can.table) %in% rownames(meta.can.tax)) 

# Make phyloseq object
# Bacteria
OTU = otu_table(bac.can.table, taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(bac.can.tax))
MAP = sample_data(can.map)
bac.can.physeq = phyloseq(OTU, TAX, MAP)

# Microbial Eukaryotes
OTU = otu_table(euk.can.table, taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(euk.can.tax))
MAP = sample_data(can.map)
euk.can.physeq = phyloseq(OTU, TAX, MAP)

# Fungi
OTU = otu_table(fun.can.table, taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(fun.can.tax))
MAP = sample_data(can.map)
fun.can.physeq = phyloseq(OTU, TAX, MAP)

# Metazoa
OTU = otu_table(meta.can.table, taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(meta.can.tax))
MAP = sample_data(can.map)
meta.can.physeq = phyloseq(OTU, TAX, MAP)



## Rarefaction of samples - with replacement
# Check minimum number of reads in samples
sort(colSums(bac.can.table)) # use to pick what depth you want to run rarefaction at
sort(colSums(nonbac.can.table)) # use to pick what depth you want to run rarefaction at
sort(colSums(euk.can.table)) # use to pick what depth you want to run rarefaction at
sort(colSums(fun.can.table)) # use to pick what depth you want to run rarefaction at
sort(colSums(meta.can.table)) # use to pick what depth you want to run rarefaction at

# Check species ~ sampling curve
#rarecurve(t(can.table))
# Bacteria - 12731 - drop 'Cyro-P-19, Cyro-Can-Bulk-2, Cyro-Can-Con-3'
rare.bac.can.physeq<-rarefy_even_depth(bac.can.physeq, 12731, replace = TRUE, rngseed = TRUE)
rare.bac.can.table<-data.frame(otu_table(rare.bac.can.physeq), check.names = FALSE)

# Microbial Eukaryotes - 11826 - drop 'Cyro-P-19, Cyro-Can-Bulk-5'
rare.euk.can.physeq<-rarefy_even_depth(euk.can.physeq, 11826, replace = TRUE, rngseed = TRUE)
rare.euk.can.table<-data.frame(otu_table(rare.euk.can.physeq), check.names = FALSE)

# Fungi - 476 - drop 'Cyro-P-19, Cyro-Can-Con-6, Cyro-Can-NP-13'
rare.fun.can.physeq<-rarefy_even_depth(fun.can.physeq, 476, replace = TRUE, rngseed = TRUE)
rare.fun.can.table<-data.frame(otu_table(rare.fun.can.physeq), check.names = FALSE)

# Metazoa - 727 - drop 'Cyro-P-19, Cyro-Can-Con-3'
rare.meta.can.physeq<-rarefy_even_depth(meta.can.physeq, 476, replace = TRUE, rngseed = TRUE)
rare.meta.can.table<-data.frame(otu_table(rare.meta.can.physeq), check.names = FALSE)



#rare.nonbac.can.physeq<-rarefy_even_depth(nonbac.can.physeq, 8291, replace = TRUE)
#rare.nonbac.can.table<-data.frame(otu_table(rare.nonbac.can.physeq), check.names = FALSE)

##########################################################################################################################################################################################

# Check rarefaction curves of normailzed data
rarecurve(t(meta.can.table))

# Rarecurve plots
# Plot
#out<-rarecurve(t(rare.bac.can.table))
# Output to data table
#rarecurve.out<-rarecurve(t(rare.bac.can.table), tidy = T)

bac.rarecurve<-rarecurve(t(rare.bac.can.table))
euk.rarecurve<-rarecurve(t(rare.euk.can.table))
fun.rarecurve<-rarecurve(t(rare.fun.can.table))
meta.rarecurve<-rarecurve(t(rare.meta.can.table))

##########################################################################################################################################################################################
# Set data to use
sub.otutable<-rare.bac.can.table # change for each dataset being analyzed
sub.map<-can.map

#### Betadiv calculations ####
### Bray-curtis distances ###
#bray.dist<-vegdist(t(otutable), method="bray") # Accounts for abundances and the presence/absence of each species
### Jaccard distances ###
#jac.dist<-vegdist(t(otutable), method="jaccard") # Accounts only for the presence/absence of each species

### Pacfica Aitchison Manual Method ###
# Trim out ASVs that show up 10x or less 
#count <- 5 #this is the chosen cutoff to allow at minimum 1 sequence per treatment
#sub.table <- data.frame(sub.otutable[which(apply(sub.otutable, 1, function(x){sum(x)}) > count),], check.names=F)
#dim(sub.table)

######################################
### CHANGE FOR EACH ORGANISM GROUP ###
#bac.sub.table<-sub.table
######################################

sub.table<-sub.otutable
# Impute zeros
sub.table_czm <- cmultRepl(sub.table,  label=0, method="CZM", threshold = 0.15, z.warning = 0.97) #z.warning set based on retention of all samples, threshold set to allow rare tax through filter (trying to capture nostoc)
dim(sub.table_czm)
# Calculate Distances
aitch.dist<-vegdist(t(sub.table_czm), method = "aitchison")
dim(as.matrix(aitch.dist))


##########################################################################################################################################################################################

#### Plot dissmilartiy matrix as PCoA DPF ####
## Define variables for plot code
plot.dm<-as.matrix(aitch.dist) # Change the source of the plot data here
plot.map<-sub.map[rownames(sub.map) %in% rownames(as.matrix(plot.dm)),] # Change the source of the metadata here
sub.plot.dm<-plot.dm
sub.plot.map<-plot.map
# Define further subset of samples to plot
#sub.plot.map<-subset(plot.map, plot.map$SampleTreatment != "Bulk" & plot.map$SampleOrigin != "Commonwealth Glacier")
#sub.plot.dm<-subset(as.matrix(plot.dm), rownames(plot.dm) %in% rownames(sub.plot.map), select = colnames(plot.dm) %in% rownames(sub.plot.map))


pdf("Cryo2024_bac_aitch_rare.pdf") # Name of file output, CHANGE ME as needed
# Plotting 
# FUNCTION:
    Plot_ConvexHull<-function(xcoord, ycoord, lcolor){
      hpts <- chull(x = xcoord, y = ycoord)
      hpts <- c(hpts, hpts[1])
      lines(xcoord[hpts], ycoord[hpts], col = lcolor)
    } 
    # END OF FUNCTION
# Now run the Principle Coordinate Analysis ("pcoa") in package ape:
    pcoa.pts<-pcoa(sub.plot.dm,correction="cailliez")
    x.minimum<-min(pcoa.pts$vectors[,1])
    x.maximum<-max(pcoa.pts$vectors[,1])
    y.minimum<-min(pcoa.pts$vectors[,2])
    y.maximum<-max(pcoa.pts$vectors[,2])

    # And to be fancy, b/c Jack put the time into figuring this out,
    # calculate the % variation explained by each axis
    # getting percent explained by each PC vector
    vars_percent <- (pcoa.pts$values$Eigenvalues / sum(pcoa.pts$values$Eigenvalues)) * 100
# Step 1: make very simple plot, no colors
par(mar = c(5,5,5,1)) 
   
    plot(pcoa.pts$vectors[,2] ~ pcoa.pts$vectors[,1],
         xlab=paste("PCoA1: ", round(vars_percent[1], 2), "%", sep=""),
         ylab=paste("PCoA1: ", round(vars_percent[2], 2), "%", sep=""),
         cex=0.1, cex.lab=1.5, cex.axis=1.5, col="white"
         ,main="Cryo2024: Bacteria", cex.main=2 # CHANGE this to be the title of the plot
         ,xlim=c(x.minimum-0.05, x.maximum+0.05), ylim=c(y.minimum-0.05, y.maximum+0.05)
)
    # Step 2: now subset vectors for the positions in the alpha file that correspond to cohcryo
    map.can.bulk <- which(sub.plot.map$SampleTreatment == "Bulk" & sub.plot.map$SampleOrigin == "Canada Glacier")
    map.can.ctrl <- which(sub.plot.map$SampleTreatment == "Control" & sub.plot.map$SampleOrigin == "Canada Glacier") ## CHANGE these depending on the number of categories in your variable of interest
    map.n <- which(sub.plot.map$SampleTreatment == "N") ## CHANGE these depending on the number of categories in your variable of interest
    map.p <- which(sub.plot.map$SampleTreatment == "P") ## CHANGE these depending on the number of categories in your variable of interest
    map.np <- which(sub.plot.map$SampleTreatment == "NP") ## CHANGE these depending on the number of categories in your variable of interest
   
    # Step 3: and plot the points for cohcryo samples in red over the top using points()
    # Add a set of points and Plot_ConvexHull functions for each category in your variable
    # If may have to remove or add category specific plots as needed
   
    points(pcoa.pts$vectors[map.can.bulk,2] ~ pcoa.pts$vectors[map.can.bulk,1],
           xlab=paste("PCoA1: ", round(vars_percent[1], 2), "%", sep=""),
           ylab=paste("PCoA2: ", round(vars_percent[2], 2), "%", sep=""),
           pch=15, col="#A0A0A0", cex.lab=1.5, cex.axis=1.5
         ,xlim=c(x.minimum-0.05, x.maximum+0.05), ylim=c(y.minimum-0.05, y.maximum+0.05)
)
    Plot_ConvexHull(xcoord = pcoa.pts$vectors[map.can.bulk,1], ycoord = pcoa.pts$vectors[map.can.bulk,2], lcolor = "#A0A0A0")
 
    points(pcoa.pts$vectors[map.can.ctrl,2] ~ pcoa.pts$vectors[map.can.ctrl,1],
           xlab=paste("PCoA1: ", round(vars_percent[1], 2), "%", sep=""),
           ylab=paste("PCoA2: ", round(vars_percent[2], 2), "%", sep=""),
           pch=15, col="#000000", cex.lab=1.5, cex.axis=1.5
         ,xlim=c(x.minimum-0.05, x.maximum+0.05), ylim=c(y.minimum-0.05, y.maximum+0.05)
)
    Plot_ConvexHull(xcoord = pcoa.pts$vectors[map.can.ctrl,1], ycoord = pcoa.pts$vectors[map.can.ctrl,2], lcolor = "#000000")
    
    points(pcoa.pts$vectors[map.n,2] ~ pcoa.pts$vectors[map.n,1],
           xlab=paste("PCoA1: ", round(vars_percent[1], 2), "%", sep=""),
           ylab=paste("PCoA2: ", round(vars_percent[2], 2), "%", sep=""),
           pch=15, col="#00CC00", cex.lab=1.5, cex.axis=1.5
         ,xlim=c(x.minimum-0.05, x.maximum+0.05), ylim=c(y.minimum-0.05, y.maximum+0.05)
)
    Plot_ConvexHull(xcoord = pcoa.pts$vectors[map.n,1], ycoord = pcoa.pts$vectors[map.n,2], lcolor = "#00CC00")

    points(pcoa.pts$vectors[map.p,2] ~ pcoa.pts$vectors[map.p,1],
           xlab=paste("PCoA1: ", round(vars_percent[1], 2), "%", sep=""),
           ylab=paste("PCoA2: ", round(vars_percent[2], 2), "%", sep=""),
           pch=15, col="#D4D410", cex.lab=1.5, cex.axis=1.5
         ,xlim=c(x.minimum-0.05, x.maximum+0.05), ylim=c(y.minimum-0.05, y.maximum+0.05)
)
    Plot_ConvexHull(xcoord = pcoa.pts$vectors[map.p,1], ycoord = pcoa.pts$vectors[map.p,2], lcolor = "#D4D410")

    points(pcoa.pts$vectors[map.np,2] ~ pcoa.pts$vectors[map.np,1],
           xlab=paste("PCoA1: ", round(vars_percent[1], 2), "%", sep=""),
           ylab=paste("PCoA2: ", round(vars_percent[2], 2), "%", sep=""),
           pch=15, col="#102BD4", cex.lab=1.5, cex.axis=1.5
         ,xlim=c(x.minimum-0.05, x.maximum+0.05), ylim=c(y.minimum-0.05, y.maximum+0.05)
)
    Plot_ConvexHull(xcoord = pcoa.pts$vectors[map.np,1], ycoord = pcoa.pts$vectors[map.np,2], lcolor = "#102BD4")

dev.off

##########################################################################################################################################################################################

pdf("legend.pdf")
# Plotting 
# FUNCTION:
    Plot_ConvexHull<-function(xcoord, ycoord, lcolor){
      hpts <- chull(x = xcoord, y = ycoord)
      hpts <- c(hpts, hpts[1])
      lines(xcoord[hpts], ycoord[hpts], col = lcolor)
    } 
    # END OF FUNCTION
# Now run the Principle Coordinate Analysis ("pcoa") in package ape:
    pcoa.pts<-pcoa(sub.plot.dm,correction="cailliez")
    x.minimum<-min(pcoa.pts$vectors[,1])
    x.maximum<-max(pcoa.pts$vectors[,1])
    y.minimum<-min(pcoa.pts$vectors[,2])
    y.maximum<-max(pcoa.pts$vectors[,2])

    # And to be fancy, b/c Jack put the time into figuring this out,
    # calculate the % variation explained by each axis
    # getting percent explained by each PC vector
    vars_percent <- (pcoa.pts$values$Eigenvalues / sum(pcoa.pts$values$Eigenvalues)) * 100
# Step 1: make very simple plot, no colors
par(mar = c(5,5,5,1)) 
   
    plot(pcoa.pts$vectors[,2] ~ pcoa.pts$vectors[,1],
         xlab=paste("PCoA1: ", round(vars_percent[1], 2), "%", sep=""),
         ylab=paste("PCoA1: ", round(vars_percent[2], 2), "%", sep=""),
         cex=0.1, cex.lab=1.5, cex.axis=1.5, col="white"
         ,main="Legend", cex.main=2 # CHANGE this to be the title of the plot
         ,xlim=c(x.minimum-0.05, x.maximum+0.05), ylim=c(y.minimum-0.05, y.maximum+0.05)
)
	legend(x.maximum-25,y.maximum-5, legend=c("Bulk","Control","+N","+P","+NP"), 
		col=c("#A0A0A0","#000000","#00CC00","#D4D410","#102BD4"),
			pch=c(15,15,15,15,15), cex=1.2,
			box.lwd = 0, box.lty=0) # Add labels, colors, and point shape for each category you want to plot
dev.off()
##########################################################################################################################################################################################

# Betadiv Stats
sub.plot.dm<-plot.dm
sub.plot.map<-plot.map


adonis2(sub.plot.dm ~ Specific.Treatment, data = sub.plot.map)

pairwise.adonis2(sub.plot.dm ~ Specific.Treatment, data = sub.plot.map)
adonisresults<-data.frame(pairwise.adonis(sub.plot.dm, factors=sub.plot.map$Specific.Treatment))
adonisresults
p.adjust(adonisresults$p.value, method = "BH")
##########################################################################################################################################################################################

#### Alphadiv plots ####
sub.plot.dm<-plot.dm
sub.plot.map<-plot.map

#Calcualte hill numbers
hRichness <- hill_taxa(t(sub.table), q=0)                                                                                               
hShannon <- hill_taxa(t(sub.table), q=1)    # maybe use czm corrected table for this one                                                                                           
hInvSimpson <- hill_taxa(t(sub.table), q=2)    # maybe use czm corrected table for this one

# combine into a single data table
alphadiv<-as.data.frame(cbind(hShannon,hInvSimpson,hRichness))
alternative.alphadiv<-subset(alphadiv, rownames(alphadiv) %in% rownames(sub.plot.map))
rownames(alternative.alphadiv) == rownames(sub.plot.map)

#write.table(alternative.alphadiv, "euk_noembryophyta_total_alphadiv.txt", sep='\t')
# Define plot variables
plot.alpha<-alternative.alphadiv
alphaplot.map<-sub.plot.map

# Plot Box and Whisker plots for alpha-diversity
pdf("Cryo2024_metazoa_richness_rare.pdf") # Name of file output, CHANGE ME as needed
for(i in 1:ncol(plot.alpha)){
	name<-colnames(plot.alpha)[i]
	plot.data<-cbind(plot.alpha[,name], alphaplot.map["Specific.Treatment"]) # CHANGE this to change which variable in your metadata you want to plot by
	plot.data$Specific.Treatment<-factor(plot.data$Specific.Treatment,levels=c("Bulk","Canada Control","N","P","NP"))
	
	if(name == "hRichness") {
		par(mar=c(4.5,4.5,3.1,2.1))
		boxplot(plot.data[,1] ~ factor(plot.data[,2]), main="", ylab="Observed ASVs (per 1g of sample)", las=1,  # CHANGE title here for plot titles
			col = c("#A0A0A0","gray26","#00CC00","#D4D410","#102BD4"), cex.lab=1.5, cex.main=2, cex.axis=1.1,
			xaxt = "n", xlab="")
			axis(1, at = 1:5, labels = c("Bulk","Canada Control","+N","+P","+NP"), cex.axis = 1.5, las=2)
	} #else if(name == "PD_whole_tree") {
		#	par(mar=c(8.1,4.1,4.1,2.1))
		#boxplot(data[,1] ~ factor(data[,2]), main=c("Nematodes (no Embryophyta) Community: ",name), ylab="Phylogenetic Diversity", xlab="Site", las=1, # CHANGE title here for plot titles
		#	col = c("#002060","#C00000"))
	#} else {
	#	par(mar=c(8.1,4.1,4.1,2.1))
	#	boxplot(data[,1] ~ factor(data[,2]), main=c("Nematodes (no Embryophyta) Community: ",name), ylab=paste(name," Index"), xlab="Site", las=1,  # CHANGE title here for plot titles
	#		col = c("#002060","#C00000"))
	#}
}
dev.off()

##########################################################################################################################################################################################

## Alphadiv Stats
summary(glm(alternative.alphadiv$hRichness ~ Specific.Treatment, data = alphaplot.map))
#summary(glm(alternative.alphadiv$hRichness ~ Bulk+NP.Treat+P.Treat+N.Treat+Ctrl, data = alphaplot.map))

summary(glm(alternative.alphadiv$hShannon ~ Specific.Treatment, data = alphaplot.map))
#summary(glm(alternative.alphadiv$hShannon ~ Bulk+NP.Treat+P.Treat+N.Treat+Ctrl, data = alphaplot.map))

summary(glm(alternative.alphadiv$hInvSimpson ~ Specific.Treatment, data = alphaplot.map))
#summary(glm(alternative.alphadiv$hInvSimpson ~ Bulk+NP.Treat+P.Treat+N.Treat+Ctrl, data = alphaplot.map))


# Summarize values
for ( i in 1:ncol(alternative.alphadiv) ){
	print(colnames(alternative.alphadiv)[i])
	
	for ( a in 1:length(unique(alphaplot.map$Specific.Treatment)) ){
		trt<-unique(alphaplot.map$Specific.Treatment)[a]
		print(trt)
		working.dat<-alternative.alphadiv[rownames(alternative.alphadiv) %in% rownames(alphaplot.map[alphaplot.map$Specific.Treatment == trt,]),i]
		print(c(mean(working.dat),sd(working.dat),min(working.dat),max(working.dat)))
	}
}
##########################################################################################################################################################################################

## Extracting Abundant Taxa ##
# Convert count abundance table to proportional abundances
sub.table<-bac.can.table
prop.table<-prop.table(as.matrix(sub.table), 2)*100
abundsort.table<-prop.table[order(rowSums(prop.table), decreasing = TRUE),]

# Determine Most Abundant ASVs by Treatment
# Subset map to target treatment samples for 16S seq table
bac.bulk.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "Bulk",])]), decreasing = T)[1:5])
bac.ctrl.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "Canada Control",])]), decreasing = T)[1:5])
bac.N.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "N",])]), decreasing = T)[1:5])
bac.P.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "P",])]), decreasing = T)[1:5])
bac.NP.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "NP",])]), decreasing = T)[1:5])

bac.allabundant_taxa<-c(bac.bulk.top15asvIDs,bac.ctrl.top15asvIDs,bac.N.top15asvIDs,bac.P.top15asvIDs,bac.NP.top15asvIDs)

bac.top15_table<-subset(abundsort.table, rownames(abundsort.table) %in% bac.allabundant_taxa)
bac.top15_table_tax<-subset(taxonomies, rownames(taxonomies) %in% rownames(top15_table))


# Calculate means and standard deviations 
	## Loop through treatments starting here
# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "Bulk",]
trt.subset.top15_table<-bac.top15_table[,colnames(bac.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"Bulk"
bulk.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)

# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "Canada Control",]
trt.subset.top15_table<-bac.top15_table[,colnames(bac.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"Control"
ctrl.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)

# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "N",]
trt.subset.top15_table<-bac.top15_table[,colnames(bac.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"N"
N.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)

# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "P",]
trt.subset.top15_table<-bac.top15_table[,colnames(bac.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"P"
P.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)


# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "NP",]
trt.subset.top15_table<-bac.top15_table[,colnames(bac.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"NP"
NP.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)

# Combine means and sds into plottable matrix
bac.top_all_plot_mat<-cbind(bulk.top15_plot_mat[,1:2],ctrl.top15_plot_mat[,1:2],N.top15_plot_mat[,1:2],P.top15_plot_mat[,1:2],NP.top15_plot_mat[,1:12])
bac.top_all_plot_mat<-bac.top_all_plot_mat[order(bac.top_all_plot_mat$phylum,bac.top_all_plot_mat$genus),]


## Set plot variables
# To label based on ASV IDs 
# Set asv axis as a factor so you can order the bars
# This can be overwritten later using scale_x_discrete() to relabel the axis labels
plot_mat<-NP.top15_plot_mat[order(NP.top15_plot_mat$phylum,NP.top15_plot_mat$genus),] # change input data object
samples <- factor(rownames(plot_mat),levels=rownames(plot_mat))

value<-plot_mat$Mean
sd<-plot_mat$Sterr
mycols<-plot_mat$hexcode
phylum <- plot_mat$phylum
genus <- plot_mat$genus

# Create taxa group of interest and asvID together for axis labels
asv_labels<-paste(paste(genus,samples, sep =" ("),")",sep="")
#asv_labels<-genus

pdf("NP_bac_asv_relabundances3.pdf")
ggplot(plot_mat, aes(x=samples, y=value, fill=mycols), fill=mycols) +
#ggplot(plot_mat, aes(x=samples, y=value)) +
    geom_bar(aes(fill=mycols), stat="identity", fill=mycols) +
    #geom_bar(stat="identity") +
    geom_errorbar(aes(x=samples, ymin=value-sd, ymax=value+sd), width=0.4, colour="black", alpha=0.9, size=0.5) +
			labs(y = "Percent Abundance (%)", x = "Abundant ASVs", title = "", color = "Legend") +
			theme(axis.ticks.length = unit(3, "pt"),
				axis.title.x = element_text(colour = "black"),
				axis.title.y = element_text(colour = "black"),
				panel.background = element_rect(fill = "white", color = "white"),
				title = element_text(face = "bold"),
				axis.text.x = element_text(angle=90, hjust=1, size=6, face="bold"),
				legend.position = "right",
				legend.text = element_text(colour="black", size = 6),
				panel.border = element_blank(),
				panel.grid = element_blank()
				) +
			#geom_text(aes(label = paste(round(value,digits = 2),"%", sep="")),
			#e	vjust = 2.1, hjust = ((value)/1000)-0.15, angle = 90, cex = 3) +
			scale_y_continuous(limits = c(0,16), expand = c(0, 0)) +
			scale_x_discrete(breaks=rownames(plot_mat),
				labels=asv_labels) +
			scale_fill_manual(values=mycols) +
			scale_color_manual(values = mycols)
dev.off()


## Extracting Abundant Taxa ##
# Convert count abundance table to proportional abundances
sub.table<-nonbac.can.table
prop.table<-prop.table(as.matrix(sub.table), 2)*100
abundsort.table<-prop.table[order(rowSums(prop.table), decreasing = TRUE),]

# Subset map to target treatment samples for 18S seq table
euk.bulk.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "Bulk",])]), decreasing = T)[1:5])
euk.ctrl.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "Canada Control",])]), decreasing = T)[1:5])
euk.N.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "N",])]), decreasing = T)[1:5])
euk.P.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "P",])]), decreasing = T)[1:5])
euk.NP.top15asvIDs<-names(sort(rowSums(prop.table[,colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "NP",])]), decreasing = T)[1:5])

euk.allabundant_taxa<-c(euk.bulk.top15asvIDs,euk.ctrl.top15asvIDs,euk.N.top15asvIDs,euk.P.top15asvIDs,euk.NP.top15asvIDs)

euk.top15_table<-subset(abundsort.table, rownames(abundsort.table) %in% euk.allabundant_taxa)
euk.top15_table_tax<-subset(taxonomies, rownames(taxonomies) %in% rownames(top15_table))



# Calculate means and standard deviations 
	## Loop through treatments starting here
# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "Bulk",]
trt.subset.top15_table<-euk.top15_table[,colnames(euk.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"Bulk"
bulk.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)

# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "Canada Control",]
trt.subset.top15_table<-euk.top15_table[,colnames(euk.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"Control"
ctrl.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)

# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "N",]
trt.subset.top15_table<-euk.top15_table[,colnames(euk.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"N"
N.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)

# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "P",]
trt.subset.top15_table<-euk.top15_table[,colnames(euk.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"P"
P.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)


# Subset mapping object
trt.subset.map<-plot.map[plot.map$Specific.Treatment == "NP",]
trt.subset.top15_table<-euk.top15_table[,colnames(euk.top15_table) %in% rownames(trt.subset.map)]

top15_table<-trt.subset.top15_table

top15_plot_mat<-apply(top15_table, 1, mean)
se=function(x){sd(x)/sqrt(length((x)))}
top15_plot_mat<-cbind(top15_plot_mat,apply(top15_table, 1, se)) # had to use standard error due to high variation
colnames(top15_plot_mat)<-c("Mean","Sterr")
top15_tax<-taxonomies[rownames(taxonomies) %in% rownames(top15_plot_mat),]
top15_tax_ordered<-top15_tax[rownames(top15_plot_mat),]
top15_plot_mat<-cbind(top15_plot_mat,top15_tax_ordered)
hexcode<-fullphylumcolors[top15_plot_mat$phylum,"Hexcode"]
treatment<-"NP"
NP.top15_plot_mat<-cbind(top15_plot_mat,hexcode,treatment)

# Combine means and sds into plottable matrix
euk.top_all_plot_mat<-cbind(bulk.top15_plot_mat[,1:2],ctrl.top15_plot_mat[,1:2],N.top15_plot_mat[,1:2],P.top15_plot_mat[,1:2],NP.top15_plot_mat[,1:12])
euk.top_all_plot_mat<-euk.top_all_plot_mat[order(euk.top_all_plot_mat$phylum,euk.top_all_plot_mat$genus),]

## Set plot variables
# To label based on ASV IDs 
# Set asv axis as a factor so you can order the bars
# This can be overwritten later using scale_x_discrete() to relabel the axis labels
plot_mat<-bulk.top15_plot_mat[order(bulk.top15_plot_mat$phylum,bulk.top15_plot_mat$genus),] # change input data object
samples <- factor(rownames(plot_mat),levels=rownames(plot_mat))

value<-plot_mat$Mean
sd<-plot_mat$Sterr
mycols<-plot_mat$hexcode
phylum <- plot_mat$phylum
genus <- plot_mat$genus

# Create taxa group of interest and asvID together for axis labels
asv_labels<-paste(paste(genus,samples, sep =" ("),")",sep="")
#asv_labels<-genus

pdf("bulk_euk_asv_relabundances3.pdf")
ggplot(plot_mat, aes(x=samples, y=value, fill=mycols), fill=mycols) +
#ggplot(plot_mat, aes(x=samples, y=value)) +
    geom_bar(aes(fill=mycols), stat="identity", fill=mycols) +
    #geom_bar(stat="identity") +
    geom_errorbar(aes(x=samples, ymin=value-sd, ymax=value+sd), width=0.4, colour="black", alpha=0.9, size=0.5) +
			labs(y = "Percent Abundance (%)", x = "Abundant ASVs", title = "", color = "Legend") +
			theme(axis.ticks.length = unit(3, "pt"),
				axis.title.x = element_text(colour = "black"),
				axis.title.y = element_text(colour = "black"),
				panel.background = element_rect(fill = "white", color = "white"),
				title = element_text(face = "bold"),
				axis.text.x = element_text(angle=90, hjust=1, size=6, face="bold"),
				legend.position = "right",
				legend.text = element_text(colour="black", size = 6),
				panel.border = element_blank(),
				panel.grid = element_blank()
				) +
			#geom_text(aes(label = paste(round(value,digits = 2),"%", sep="")),
			#e	vjust = 2.1, hjust = ((value)/1000)-0.15, angle = 90, cex = 3) +
			scale_y_continuous(limits = c(0,62), expand = c(0, 0)) +
			scale_x_discrete(breaks=rownames(plot_mat),
				labels=asv_labels) +
			scale_fill_manual(values=mycols) +
			scale_color_manual(values = mycols)
dev.off()

################################################################################################################
legend_taxa<-sort(unique(bulk.top15_plot_mat$phylum))

# Bacteria phylum colors in order for top15
#colrs<-c("#FFE4C4","#0000EE","#7FFF00","#98F5FF","#EEEE00","#BF3EFF")
# Bacteria phylum colors in order for top5
#colrs<-c("#FFE4C4","#0000EE","#7FFF00","#BF3EFF")
# Euk phylum colors in order for top15
#colrs<-c("#009ACD","#CDC0B0","#008B00","#53868B","#458B00","#98FB98","#B22222","#8B1C62","#EE2C2C")
# Euk phylum colors in order for top5
colrs<-c("#009ACD","#CDC0B0","#008B00","#458B00","#98FB98","#EE2C2C")

pdf("euk_barplot_legend_top5.pdf", width = 2, height = 2.5)
par(mar = c(1,1,0,1), xpd = TRUE) # bottom, left, top, right
plot.new()
legend(0,1, legend=legend_taxa, 
	fill=colrs, text.col = text_color, title = "Phyla", title.adj = 0.2,
	pch=15, cex=0.8, box.lwd = 0, box.lty=0, border = "black") # Add labels, colors, and point shape for each category you want to plot
dev.off()

################################################################################################################

## Extracting Abundant Taxa ##
# Convert count abundance table to proportional abundances
sub.table<-bac.can.table
#sub.table<-nonbac.can.table
prop.table<-prop.table(as.matrix(sub.table), 2)*100


# Run Wilcoxon test on relative abundances
# Extract P and non-P values for each abundant ASV
# Change treatment top 15 ASV IDs object to compare taxa from each treatment
# Change taxa plot matrix for seperate data sets
P.treatments<-prop.table[rownames(prop.table) %in% rownames(bac.top_all_plot_mat),colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "NP" | plot.map$Specific.Treatment == "P",])]
#P.treatments<-prop.table[rownames(prop.table) %in% rownames(euk.top_all_plot_mat),colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "NP" | plot.map$Specific.Treatment == "P",])]
nonP.treatments<-prop.table[rownames(prop.table) %in% rownames(bac.top_all_plot_mat),colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "N" | plot.map$Specific.Treatment == "Canada Control",])]
#nonP.treatments<-prop.table[rownames(prop.table) %in% rownames(euk.top_all_plot_mat),colnames(prop.table) %in% rownames(plot.map[plot.map$Specific.Treatment == "N" | plot.map$Specific.Treatment == "Canada Control",])]
all.treatments<-prop.table[rownames(prop.table) %in% rownames(bac.top_all_plot_mat),]
#all.treatments<-prop.table[rownames(prop.table) %in% rownames(euk.top_all_plot_mat),]

# Wilcoxon test between P and nonP treatments
for (i in 1:nrow(P.treatments)){
print(rownames(P.treatments)[i])
out<-wilcox.test(P.treatments[i,], nonP.treatments[i,])
print(out$p.value)
}

# Run Kruskal - Wallis Tests on relative abundances
# Remove bulk samples from analysis to compare effect of nutrient addtion treatment to controls
nonbulk.treatments<-cbind(P.treatments,nonP.treatments)
tab<-nonbulk.treatments[match(rownames(bac.top_all_plot_mat),rownames(nonbulk.treatments)),] # change matrix that will be used to order rows
nonbulk.map<-plot.map[rownames(plot.map) %in% colnames(nonbulk.treatments),]
tab<-tab[,rownames(nonbulk.map)]

# With bulk samples
tab<-all.treatments[match(rownames(bac.top_all_plot_mat),rownames(all.treatments)),] # change matrix that will be used to order rows
tab<-tab[,rownames(can.map)]

data.out<-data.frame(nrow=15,ncol=2)
for(i in 1:nrow(tab)){
mi<-kruskal.test(tab[i,] ~ Specific.Treatment, data=can.map)
name<-rownames(tab)[i]
print(rownames(tab)[i])
row<-rownames(tab)[i]
taxonomy<-factor(tax[rownames(tax) == name,])
data.out[i,1]<-mi$statistic
data.out[i,2]<-mi$p.value
#print(taxonomy)
#print(mi)
#pairwise_result <- pairwise.wilcox.test(tab[i,], g=nonbulk.map$Specific.Treatment, p.adjust.method = "BH")
#print(pairwise_result)
}






#############################################################################################################################
## Rarefaction plots and sequence abundance plots

# Rarecurves
mem.maxVSize(vsize=16000000000)
pdf("bac_rarecurve_wolabel.pdf")
rarecurve(t(bac.can.table))
rarecurve(t(bac.can.table), labels = F)
dev.off()

bac.rare.dat<-rarecurve(t(bac.can.table), tidy = TRUE)
euk.rare.dat<-rarecurve(t(euk.can.table), tidy = TRUE)


#ordilabel(cbind(rowSums(bac.can.table)+100, specnumber(bac.can.table)), labels=colnames(bac.can.table))
tmp<-make_mob_in(t(nonbac.can.table), can.map)

pdf("euk_rareplot_v2.pdf")
plot_rarefaction(tmp, group_var = 'Specific.Treatment', method = 'IBR', col = c("#A0A0A0","#000000","#00CC00","#102BD4","#D4D410"),leg_loc='loweright')
dev.off()

# ggplot rarecurves
bac.rarecurve.dat<-rarecurve(t(bac.can.table), tidy = T)
euk.rarecurve.dat<-rarecurve(t(nonbac.can.table), tidy = T)


# Abundances
plot.data<-cbind(apply(t(nonbac.can.table),1,sum), can.map["Specific.Treatment"]) # adjust input for different data sets

pdf("euk_seq_abundances.pdf")
plot.data$Specific.Treatment<-factor(plot.data$Specific.Treatment,levels=c("Bulk","Canada Control","N","P","NP"))
boxplot(plot.data[,1] ~ plot.data[,2], main="18S Sequence Abundance", ylab="No. of Sequences", las=1,  # CHANGE title here for plot titles
			col = c("#A0A0A0","gray26","#00CC00","#D4D410","#102BD4"), cex.lab=1.5, cex.main=2, cex.axis=0.75,
			xaxt = "n", xlab="")
			axis(1, at = 1:5, labels = c("Bulk","Canada Control","+N","+P","+NP"), cex.axis = 1.5, las=2)
dev.off()


