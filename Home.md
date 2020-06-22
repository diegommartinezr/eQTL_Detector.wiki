Welcome to the eQTL_Detector wiki!


\pagebreak

# Abstract

Access to both DNA and RNA genotyping technologies have opened a new paradigm in the mapping of complex characters, these are based on the evaluation of the interaction of the genotype and other variables such as methylations, proteins or levels of gene expression, in relation to this last variable, expression QTLs (eQTL) try to determine the level of expression of each gene based on each of the variants of the organisms in whole genome basis, the variants can be close to the gene of interest, in a range of 1Mb, _cis_-eQTL, or distant in a range greater than 1 Mb, called _trans_-eQTL. The amount of data necessary to perform this type of studies requires the use of tools that are easy to implement and that guarantee reproducible results. The use of containers in bioinformatics has been one of the solutions to this problem, then Docker is one of the most widely used. On the other hand, different tools that can map eQTL have existed for more than a decade, but there is one that stands out above the others, QTLtools, an application easy to implement, efficient in the use of hardware and also contains different modules that goes from quality control of samples to the co-localization of eQTL with GWAS hits. In this work we present eQTL_Detector, an automated pipeline that uses the QTLtools modules as a base and integrates them into a container that generates a report using the statistical software R and R Markdown functionalities for the creation of the report. In addition, in this work we describes each  of the steps of this pipeline describing the inputs and outputs for each step together with their statistical foundations.



\pagebreak


# Resumen

El acceso a tecnologías de genotipado tanto de ADN como ARN han abierto una nuevo paradigma en el mapeo de caracteres complejos, estas están basadas en la evaluación de la interacción del genotipo y otras variables como metilaciones, proteínas o niveles de expresión genética, en relación a esta última variable, los denominados QTL de expresión (eQTL) tratan de determinar el nivel de expresión de cada gen en función de cada una de las variantes del genoma del organismo, las variantes pueden ser cercanas al gen de interés, en un rango de 1Mb _cis_-eQTL, o distantes en un rango mayor a 1 Mb , denominados _trans_-eQTL. La cantidad de datos necesarios para realizar este tipo de estudios requiere del uso de herramientas que sean fáciles de implementar y que garanticen resultados reproducibles, el uso de contenedores en bioinformática ha sido una de las soluciones a este problema, siendo Docker uno de los más utilizados. Por otra parte, diferentes herramientas que tienen la capacidad de realizar mapeo de eQTL existen desde hace más de una década, pero existe una que sobresale sobre sobre las otras, QTLtools, una aplicación fácil de implementar, eficiente en el uso del hardware y además contiene diferentes módulos que van desde el control de calidad de las muestras hasta la co-localización de eQTL con hits de GWAS. En este  trabajo presentamos eQTL_Detector un pipeline automatizado que utiliza como base los módulos de QTLtools y los integra en un contenedor que genera un reporte utilizando el software estadístico R y funcionalidades de R Markdown para la creación del reporte, además en el presente trabajo se describen cada uno de los pasos de este pipeline describiendo las entradas y salidas de cada paso junto con los fundamentos estadísticos de estos.


\pagebreak
\tableofcontents
\pagebreak
\listoffigures
\pagebreak
\listoftables
\pagebreak
# Introduction

Life and biological science are experiencing a _data_ _tsunami_ that is changing the way research is conducted, researchers are dealing with large amount of data provided from different sources and data analysis by integrating different techniques and tools can be challenge [@Shi2020], expression quantitative trait locus analysis (eQTL) is one of the techniques that integrate the use of genotyping data (GBS) and mRNA expression data to describe the phenotype variations, the idea of this analysis is to use genotypes as a predictor of the expression levels, then the process of identify eQTL's ends with certain variable regions highly correlated with the expression levels, those regions can be annotated as a single nucleotide polymorphism (SNPs) or variants @Nodzak2019.

eQTL's distances from the gene can be an important factor, the use of 1± Megabase of genomic sequencing is a common practice to separate two groups of eQTL's [@Gilad2008], then as definition, a _cis_-eQTL are the ones with a distance of 1± Megabase from the gene and _trans_-eQTL are the ones outside of that window or even farther, in another chromosome. eQTL analysis can be applied to different scenarios, from controlled populations with few recombinant events, like in plant breeding [@Druka2010], or large heterozygous populations for diseases [@Emilsson2008], these two types of experiments design refer to two different analysis approach, _linkage-based_ eQTL mapping and _association-based_ eQTL mapping respectively, both approaches have advantages and disadvantages, in the case of the linkage-based technique, as the strategy utilize inbred strains to map eQTL's with few recombinant regions, the result may suffer by missing some common variant not present on the selected inbred used for the study [@Gilad2008], in the case of association-base studies, they required large populations sizes that increase computer requirements and costs @Nodzak2019.

### eQTL mapping and methods

The most common model used for eQTL analysis is the lineal regression [@Shabalin2012; @Ongen2015], where each gene SNP's are encoded as 0,1 and 2 according to their alleles frequency, then the gene expression $g$ is predicted by:

$$g=\alpha+\beta s+\epsilon$$

Where $\epsilon\sim N(0,\sigma^2)$, $\beta$ will be the slope and $s$ the estimated value for each call, for $\alpha$ and $s$ the Best Linear Unbiased Estimator (BLUE) is searched, on the line fitted the $R^2$ value gives the goodness-of-fit of this line that is going from 0 to 1 depending on how well the line fit on the real values, on this procedure the hypothesis test to perform will be:

$$H_0:\beta=0$$
$$H_1:\beta\neq 0$$

A _t_-test can be performed to evaluate this hypothesis, then if the predicted lines have an slope close to zero then line will be horizontal, meaning that the values of the gene expression will not depend on the different allele frequencies, in the contrary case, when we reject the null hypothesis it mean that the values of gene expression will depend on the allele frequencies. There is a direct relationship with lineal regression and the Pearson correlation of the data ($\rho$), where the goodness-of-fit value ($R^2$) is equal to the parson correlation between $g$ and $s$, called by $\rho_{g,s}$.

$$\rho_{g,s}=\frac{cov(g,s)}{\sigma_g \sigma_s}$$
The Pearson correlation can be also tested as:

$$H_0:\rho_{g,s}=0$$
$$H_1:\rho_{g,s}\neq0$$

A common practice in eQTL analysis is to use covariates to see population stratification like gender, age or any variable related with the population under study, a simple way to add that into the model is by using:

$$g=\alpha+y x+\beta s+\epsilon$$

## Context and work justification

eQTL studies start from obtaining whole genome sequences and RNA-Seq data from populations, both type of data needs to be manipulated using terminal environment, those manipulations can include, data quality of sequences (QC) and alignment with the reference genome, from the whole genome sequence _variant calls_  can be obtained for each sample, this variant calls files include the SNP's detected with their physical location obtained from the reference genome, from the RNA-Seq data, a gene expression quantification for each sample and gene is obtained, after that, a data normalization of the expression values is performed to avoid any known or unknown artifacts in the data  [@AbbasAghababazadeh2018]. With the expression values and the SNP matrix for each sample the eQTL analysis can be performed, many tools are available for eQTL detection (Table 1.1) and most of them are implemented in R [@RR] and the other ones are developed to be used on the command line.


```{r echo=FALSE, message=FALSE, warning=FALSE}

library(readxl)
applicaciones <- read_excel("applicaciones.xlsx")
knitr::kable(applicaciones,
            caption = "List of tools available for eQTL analysis" )

```



## Objectives

### General Objectives

* Develop an automated pipeline for eQTL mapping and downnstream analysis.

* The pipeline must run through a Docker container in order to generate reproducible results and make it easy to implement.

* The pipeline must generate a report with the intermedia results for each step.

### Specifics Objectives

* The amount of coding steps for the end-user must be reduce to the minimum or order to make the end product more accessible.

* The pipeline must be publish in Git-hub to keep track of the versions and check updates.

* The Report components will be:

    * QC on RNA-Sequence
    * Check on sequence and genotyping match
    * Quantification of gene expression
    * PCA analysis results for genotyping and gene expression
    * _cis_ _eQTL mapping using nominal pass
    * _cis_ _eQTL mapping using permutation pass
    * _trans_ eQTL mapping using nominal pass
    * _trans_ eQTL mapping using permutation pass
    * Density analysis
    * Enrichment analysis
    * Co-localization with GWAS hits


## Focus and methodoloy

### About the pipeline components and the development process

Today many bioinformatic analyses implemented as pipelines are published on web services where end users can get access to powerful tools with well established work flows, these analyses can be manage in all terms by the provider of the service, EMBL-EBI [@Madeira2019] (https://www.ebi.ac.uk/),so data sources (sequences and references) and analysis the _perse_, and services where the end user can upload their own sequence data and run multiple available analysis or setup their own pipeline, Galaxy [@Afgan2018] (https://usegalaxy.org/). 

Containers that include all the required dependencies for a analysis are currently used in order to increase the reproducibility and simplify installation and configuration steps, normally bioinformatic analyses required more than 15 tools and at the same time these tools require their own dependencies [@Diao_buildinghighly-optimized], one of the most popular implementation software for containerization of bioinformatic pipelines is Docker [@Merkel2014], Docker offer to developers the possibility to setup a configuration file (Dockerfile) which include a human readable instructions to install all the required dependencies, this Dockerfile can be moved from one machine to another and implement the same process without install any other software [@Fjukstad2017], containers images normally doesn't include any dependencies and the process to install all the required tools may take some time, to avoid wasting time on compiling containers, Docker offer the Docker-hub (https://hub.docker.com/), a repository to upload to upload containers associated to a Dockerfile with the instructions to deploy specific environments with the required dependencies, apart from the required tools that a container must have, some other configurations on the container or the way it works can be administrated by using Docker-Compose [@Freeman2017], Docker-Compose consist in a .YML file that contain all the configurations, like enabling ports between the host machine and the container machine.

The Rocker Project [@Rocker_r] is a project that has publish in Docker hub different type of containers with the statistical software R [@RR], one of the container of this project has publish is __Rstudio__ (https://hub.docker.com/r/rocker/rstudio/),this container include an R Studio Server [@Racine2011] configured that can be accessed by enabling a port, this R Studio versions include R Markdown [@Markdown1; @Markdown2], a powerful tool for create reproducible reports in R. 

Bash (Bourne-again shell) is the Unix shell command language written by Brian Fox and the GNU project, this language can be used to build Bash scripts `.sh` that is normally used in combination with other application, like AWK [@aho_awk_1979], to create pipelines.

QTLtools [@Delaneau2017] is a powerful tools for eQTL analysis that include some other functionalities like QC on sequence data and some downstream analysis, as this tool works on command line environment (Table 1.1) the development of pipelines using BASH scripts can be more easy and reproducible, also we need consider that in some cases an output from one step is the input for another, then using only one tool can avoid to have issues on recognizing formats.


### Pipeline developement

eQTL_Detector was developed using two different containers, one container (eQTL_Detector_Base https://github.com/diegommartinezr/eQTL_Detector_Base) that contain the necessary tools and their dependencies, including R packages, and another container (eQTL_Detector https://github.com/diegommartinezr/eQTL_Detector) that contain the `.sh` script that run the workflow and the `.rmd` which is the R markdown script that compile a report (Figure 1.1). 

![In eQTL_Detector the use of a base container that include all the required dependencies and R packages help on reduce the time on building the container for testing and development.](Fig1.png){width=250px}

\pagebreak

## Workplan

This work was organized for a period of one academic semester, then the development of the pipeline was divided in 3 steps and one more for writing a report, the steps consist in one for the container design, which include the revision and decision of the elements (tools and R packages) that will be included in the containers, the other two steps are related to: the BASH scripting, mainly for QTLtools and file formats, and finaly the R report coding in R Markdown.

```{r echo=FALSE, message=FALSE, warning=FALSE}

library(readxl)
Gantt <- read_excel("Gantt.xlsx", col_types = c("text", 
    "text", "text", "date", "text"))
Gantt <- Gantt[,-3]
knitr::kable(Gantt,
            caption = "Milesontes for the pipeline developmet, including the number of days dedicated" )

```


## Brief summary of the obtained product

eQTL_Detector is a pipeline that use as a main tool QTLtools [@Delaneau2017] for eQTL mapping, the pipeline run the whole set of functionalities integrated in  QTLtools [@Delaneau2017] and it takes all the the outputs to build a report, the pipeline is implemented by using a Docker container that included a RStudio Server and the end user just need to provide the RNA-Seq data, the genotyping data and the annotation reference, this last part make this pipeline useful to work with different species. On the Figure 1.2 we can see how the pipeline work on _cis_-eQTL mapping and how some outputs from one step are the input in others.


![eQTL_Detector pipeline for cis eQTL mapping, in green circles the input data required, in blue squared boxes the steps performed by QTLtools and in yellow the circles the indexing steps for sequences and genotyping data. ](Fig2.png){width=350px,height=450px}

## Brief description of the chapters of this memory

The follow chapters will describe each of the steps that the pipeline execute with an explanation on the statistical methods behind, also we will explain all the outputs that the pipeline give to end user for each step.


# Indexing VCF and BAM files

To ensure the pipeline will run without problems due some issues with data format, eQTL_Detector will create the required index for VCF and BAM files, the indexing process will run before any analysis or quality checks.  For indexing RNA-Seq data (BAM) we use SAMtools [@Li2009], a sequence alignment tools that can index sequence data for BAM and SAM formats. For VCF we use Tabix [@Li2011], Tabix will create the index file for the VCF and with this procedure all the idex files required for the follow steps will in the same folder that contain the data, while the pipeline is running the end user can access to the specific folder and check if there are `.bai` files with the sames names as the sequence and genotyping data.



# Sequence QC [bamstat]

The first step in the pipeline is the quality control of the sequence data `[bamstat]`, QTLtools takes each of the BAM files for each sample and perform a counting of the number of alignment that pass the follow list of criteria:

  * The alignment is not tagged as unmapped
  * The alignment is not tagged as a secodary aligment
  * The alignment is not tagged as "_failing QC_"
  * The alignment has a mapping quality above the treshhold

Then QTLtools will use an annotation file (provided from the end user) to check the number of reads falling in a know annotation,the preferred source for the annotation file can be, in the case of RNA-seq, from ENCODE [@Novembre2008]. The output generated will include a table with the QC data for each sample with the follow fields:


  * A. The total number of sequencing reads in the BAM file
  * B. The number of mapped sequencing reads passing the `--filter-mapping-quality` (default value used)
  * C. The number of mapped sequencing reads falling within the annotations specified with
  * D. The total number of annotations in the
  * E. The number of annotations covered by at least one sequencing read

The Figure 3.1 show the values in a barplot for each column and the Figure 3.2 the stacked barplot for each samples, to eveluate if the QC looks similiar across samples, the author also recommend to evaluate the follow relations:


$$\frac{B}{A} \enspace; \frac{C}{A} \enspace;  \frac{E}{D} $$
The first and the second terms are making reference to the number of sequence mapped passing the QC threshold and the reads falling in a annotation over the total number of sequences reads, the third terms makes reference to number of annotations covered for at least one read over all annotations, to simplify this a plot with all these realtions are included on the output of bmastat (Figure 3.3).

![bamstat output 1; from left to rigth, number of sequence reads, number of mapped reads, mappped reads annotated, number of anotations, number of covered annotations by at least one sequence.](bamstat1.png){width=600px}


![bamstat output 2; for all samples analyzed, the number os sequence reads (green), number of mapped reads (red) and the number of mapped reads annotated.](bamstat2.png){width=600px}

![bamstat output 3; B/A relation for all samples (left), C/A relation for all samples (midle) and E/D realtion for all samples (rigth).](bamstat3.png){width=600px}

# Sequence to genotype matching [mbv]

The sequence genotype matching analysis [@Fort2017] is to check if there are mislabeling or contamination issues, the analysis is tacking each a VCF file with the genotyping data and a BAM file from one sample, then comparing the mapped regions of the BAM files and the concordance of the variants from the VCF the poorly covered variants are discarded and an estimation of the heterozygous level are calculated, then calculate:

  * A. The number of homozygous genotypes REF/REF covered by the reads carrying only the reference allele.
  * B. The number of homozygous genotypes REF/REF covered by at least one read carrying only the alternative allele.
  * C. The number of homozygous genotypes ALT/ALT covered by the reads carrying only the alternative allele.. 
  * D. The number of homozygous genotypes ALT/ALT covered by tat least one read carrying only the reference allele.
  * E. The number of heterozygous genotypes REF/ALT covered by reads carrying either the REF or ATL alleles.
  * F. The number of heterozygous genotypes REF/ALT covered by reads carrying REF __or__ ATL alleles.
  
Here REF = Reference Genemone and ALT = alternative allele, with this QTLtools calculate the concordance at homozygous ($C_0$) by using:

$$C_0 =\frac{A+B}{A+B+C+D}$$

And at heterozygous ($C_1$) by using:


$$C_1=\frac{E}{E+F}$$
Finally with $C_0$ and $C_1$ we make an scatter plot (Figure 4.1) for each sample, compared again the others included in the VCF file, a file for each sample is stored on the mbv folder in the Result directory.



# Quantification of gene expression [quan]

QTLtools include a program that quantify gene expression from RNA-Seq BAM files using a gene annotation file (GTF format), QTLtools quantify gene expression for each exon by counting the reads that fall on each region, then it generate BED files with row data (counts) and counts per kilobase per million reads (RPKM), then the list of outputs for each sample will be:

  * Exon counts
  * Exon RPKM
  * Gene counts
  * Gene RPKM

Then the pipeline takes the RPKM for genes and each samples and merge them to create the expression matrix that will be used on the follow steps, a visualization of all samples gene expression is preseneted in the report (Figure 5.1).


![Quantification output, ](quan1.png)

![mbv output; for aeach sample the estiamtion of the match at heterozygous and homozygous, the axis on these plots are fixed from 0 to 1 in order to compare the distribution of the values for all samples.](match1.png)

# Principal component analysis [pca]

Study populations stratification is an important step in any QTL study, normally this analysis is performed before any other analysis as a check step, principal component analysis (PCA) is a well established method to evaluate s1tratification or any structure that need to be capture and taking in count for any further step [@HosseiniVardanjani2018]. QTLtools include this analysis for gene expression and genotype data based on variants. PCA analysis on genotype data is normally used to see if there is any population structure that can enforce a QTL hits due differences on allele frequencies, it means that if there are two distant population (different co-founders) the alleles frequencies will be because of different co-founder and not because a of QTL, then correct mapped QTL need to be across both populations (). PCA on gene expression is used to capture technical variance, then the first component is used to eliminate outliers (Figure 6.1 and  6.2)

![PCA on variants output; first and second component for all samples (left), variability explanation for all compoenents (midle) and accumulated explained variability for each component (rigth).](pca1.png)

![PCA on genotypes output; first and second component for all samples (left), variability explanation for all compoenents (midle) and accumulated explained variability for each component (rigth).](pca2.png)

# _cis_-eQTL mapping using nominal pass [cis]

In this chapter we will explain how QTLtools do the _cis_-eQTL mapping using the nominal pass. QTLtools use the base code implemented in FastQTL [@Ongen2015] to perform eQTL mapping. As we mention before _cis_-eQTL analysis consist in finding statistically significant association between the gene expression (specific locus) and variants located in a window of 1 Mb or a different distance as the user decide, as this procedure need to be performed for all genes it can implicate millions of linear regressions,is important to clarify at this point that if we run 1000 linear regressions we will get 50 significant _P_-values that can be false positives, so in cases when we run millions of linear regressions this number is even higher, one solution for this problem was to apply the Bonferroni correction method [@Haynes2013], but this method can fall on creating even more false positives [@Ongen2015], in the case of QTLtools and FastQTL the use of the False Discovery Rate (FDR) [@Benjamini1995], a method that control the number of false positives tacking in count all _P_-values and their distribution, this correction method is applied to all the obtained p-vales in order to get corrected _P_-values (q-values), also this method  will be applied on the follow eQTL mapping procedures described on the next chapters. In the nominal pass analysis QTLtools calculate the nominal P-value of association between the variant and the phenotype, then all the nominal _P_-values with the information about the locations of the variants and phenotypes are storage in a `.txt` file with the follow fields:

  * 1. Phenotype ID
  * 2. Chromosome ID of the phenotype
  * 3. Phenotype start position
  * 4. Phenotype end position
  * 5. Phenotype strand orientation
  * 6. Number of variants tested in cis
  * 7. SNP phenotype distance
  * 8. ID of the tested variant
  * 9. Chromosome ID of the variant
  * 10. Start position of the variant
  * 11. End position of the variant
  * 12. Nominal P-value of association between the variant and the phenotype
  * 13. Regression slope
  * 14. Flag equal to 1 for top variants

Then we sort this file and we make a list with 30 most significant hits (Table 6.1), then we estimate the q-values for the set of the _P_-values obtained using the R package _qvalue_ [@qvalue], then we present a q-value versus _P_-values scatter plot (Figure 7.1) to evaluate the distribution of the q-values obtained from the FRD correction, also an expected versus the obtained _P_-values, also distribution of the _P_-values and the distribution of the _P_-values for the hits (Figure 7.2), to see how the hits are distributed, in terms of distance from the location of the gene, we check the frequency (Figure 7.3 A) we also check the values of the slopes of the linear regressions and their influence on the nominal _P_-values (Figure 7.3 B) and finally the distribution of the q-values. To see how the gene expression values are affected by the allele frequencies a boxplot for 16 hits are showed on the Figure 7.4.


```{r echo=FALSE, message=FALSE, warning=FALSE}

home = "C:/Users/martindi/Desktop/Master R-Training/TFM2/TFM"
setwd(home)
library(knitr)
library(readr)
library(kableExtra)
home <- getwd()
Results_cis<- file.path(home,"Results/cis_nominal")
setwd(Results_cis)

cis_nominals <- read_table2("nominals.txt", 
    col_names = FALSE)

colnames_cis <- c("phenotype ID",
                  "chromosome ID of the phenotype",
                  "start position of the phenotype",
                  "end position of the phenotype",
                  "strand orientation of the phenotype",
                  "total number of variants tested in cis",
                  "distance between the phenotype and the tested variant",
                  "ID",
                  "chromosome ID of the variant",
                  "start position of the variant",
                  "end position of the variant",
                  "nominal P-value",
                  "regression slope",
                  "flag equal to 1 is the variant is the top variant in cis")

colnames(cis_nominals) <- colnames_cis


subset_cis_nominal <- subset(cis_nominals, cis_nominals$`flag equal to 1 is the variant is the top variant in cis` == "1")



subset_cis <- subset(cis_nominals, cis_nominals$`flag equal to 1 is the variant is the top variant in cis` ==1)

knitr::kable(subset_cis[1:30,], col.names = c(1:14),
             caption = "List of top 30 cis eQTL mapped using nominal pass, the columns are,
    1. The phenotype ID,
    2. The chromosome ID of the phenotype,
    3. The start position of the phenotype,
    4. The end position of the phenotype,
    5. The strand orientation of the phenotype,
    6. The total number of variants tested in cis,
    7. The distance between the phenotype and the tested variant (accounting for strand orientation),
    8. The ID of the tested variant,
    9. The chromosome ID of the variant,
    10. The start position of the variant,
    11. The end position of the variant,
    12. The nominal P-value of association between the variant and the phenotype,
    13. The corresponding regression slope,
    14. A binary flag equal to 1 is the variant is the top variant in cis,
") %>% 
  kable_styling(font_size = 6,
                full_width = F,
                fixed_thead = T,
                latex_options = "scale_down") %>% kableExtra::landscape()

```


```{r echo=FALSE, fig.cap= "Cis nominal pass output; _P_-values again q-values obtained from the FDR correction method using the qvalue package" , fig.height=3, fig.width=4, message=FALSE, warning=FALSE}

par(las = 2)

library(qvalue)

FDR_cis_nomial <- qvalue(cis_nominals$`nominal P-value`,pi0 = 1)

cis_nominals_FDR <- cis_nominals
cis_nominals_FDR$`nominal P-value` <- FDR_cis_nomial[["qvalues"]]
cis_nominals_FDR <- cis_nominals_FDR[order(cis_nominals_FDR$`nominal P-value`),]

plot(FDR_cis_nomial[["qvalues"]],FDR_cis_nomial[["pvalues"]],
     cex.axis = 0.6,
     cex.lab =0.6,
     ylab = "_P_-values",
     xlab = "q-values",
     pch = ".",
     cex = 2,
     col = "red")

```

![cis nominal pass output; __A:__ Expected versus observed p-vales from nominal pass, __B:__ distribution of the _P_-values and __C:__ distribution of the hits selection by QTLtools.](cis1.png)


![cis nominal pass output; __A:__ The distance between the phenotype and the tested variant for hits eQTL in cis nominal pass, __B:__ slope of the regression versus the nominal p-value and __C:__ the distribution of the q-values. ](cis2.png)


![cis nominal pass output; Gene expression for the differet allele frequencies on the to 16 eQTTL's mapped using nominal pass.](cis3.png)
\pagebreak

# Cis eQTL mapping using permutation pass [cis]

In the permutation pass analysis QTLtools takes a number of permutations to adjusts nominal _P_-values from multiple testing to characterize the null distribution of the _P_-values [@Montgomery2010], then FastQTL and QTLtools utilize the beta distribution to characterize the null distribution of the _P_-values.

The beta distribution is build typically from 100 to 1000 permutations using the maximum likelihood estimation, then in order to adjuted _P_-values at any significance level without run all possible permutations, an approximation method based on the beta distribution is used as it is well know that the distribution of _P_-values are beta distributed [@Dudbridge2004]. The $k^{th}$ smallest _P_-value from $n$ permutations is distributed as:

$$U \sim Beta(k,n)$$

Then they propose to model the smallest _P_-value from $L$ tests with a random beta distributed ($K=1$ and $n=L$), but as we are looking into regions that are in fact correlated, due the linkage disequilibrium (__LD__), then independence of the $L$ test performed is not, so QTLtools does not fix $n$ and  $k$ _a_ _priori_, instead of that they use a maximum likelihood estimation for those parameters [@Galwey2009], so basically they run $R$ permutations to a null vector of _P_-values ${p_1,...,p_R}$, to do that they use:

$$L(k,n|p_1,...,p_R)=(k-1) \sum^R_{r=1}lnp_r+(n-1)\sum^R_{r=1}ln(1-p_r)- Rln \left[ \frac{\Gamma (k) \Gamma (n)}{\Gamma (kn)} \right]$$
Then an approximation of an adjusted _P_-value ($p_b$) from the best nominal _P_-value $p_n$ fitt the beta distribution by:

$$p_b=P(U \le p_n )$$
With the beta p-values QTL tools retrieve a `.txt` file with the follow fields: 

  * 1. Phenotype ID
  * 2. Chromosome ID of the phenotype
  * 3. Start position of the phenotype
  * 4. End position of the phenotype
  * 5. Strand orientation of the phenotype
  * 6. Total number of variants tested in cis
  * 7. Distance between the phenotype and the tested variant (accounting for strand orientation)
  * 8. ID of the top variant
  * 9. Chromosome ID of the top variant
  * 10. Start position of the top variant
  * 11. End position of the top variant
  * 12. Number of degrees of freedom used to compute the _P_-values
  * 13. Dummy field
  * 14. First parameter value of the fitted beta distribution
  * 15. Second parameter value of the fitted beta distribution (it also gives the effective number of independent tests in the region)
  * 16. Nominal P-value of association between the phenotype and the top variant in cis
  * 17. Regression slope
  * 18. P-value of association adjusted for the number of variants tested in cis given by the direct method (i.e. empirircal _P_-value)
  * 19. P-value of association adjusted for the number of variants tested in cis given by the fitted beta distribution. We strongly recommend to use this adjusted P-value in any downstream analysis

Then we make some visualization (Figure 8.1) and we present the most relevant hits the beta distribuited pvalues are also passed thrugh the FDR correction (Table 8.1).


![cis permutation pass output; __A:__ Distribution of the _P_-values for the association between the expression and the variant call. __B:__ Distribution of the Beta _P_-values. __C:__ Beta _P_-values versus the p-values from the gene expression due the different allele frequences. __D:__ Empirical _P_-values versus the beta _P_-values, __E:__ beta _P_-values versus the _q_-values. __F:__  Distribution of the _q_-values. All the distribution plots include a red line that indicate the mean ov the _p_ or _q_ values vector.](cis_pem.png)

```{r echo=FALSE, message=FALSE, warning=FALSE}


library(knitr)
library(readr)
home <- getwd()
Results_Cis_Permutations<- file.path(home,"Results/cis_permutation")
setwd(Results_Cis_Permutations)

cis_permutation <- read_table2("permutation.txt", 
    col_names = FALSE)


colnames_cis_permutation <- c("phenotype ID",
                              "chromosome ID of the phenotype",
                              "start position of the phenotype",
                              "end position of the phenotype",
                              "strand orientation of the phenotype",
                              "total number of variants tested in cis",
                              "distance between the phenotype and the tested variant",
                              "ID",
                              "chromosome ID of the top variant",
                              "start position of the top variant",
                              "end position of the top variant",
                              "number of degrees of freedom used to compute the P-values",
                              "Dummy",
                              "first parameter value of the fitted beta distribution",
                              "second parameter value of the fitted beta distribution",
                              "P-value of association between the phenotype and the top variant in cis",
                              "regression slope",
                              "empirircal P-value",
                              "beta distribution P-value")


colnames(cis_permutation) <- colnames_cis_permutation

library(qvalue)

d<- read_table2("permutation.txt", 
    col_names = FALSE)

d=d[!is.na(d$X19),]

d$qval=qvalue(d$X19)$qvalue


cis_permutation_FDR <- d

colnames(cis_permutation_FDR) <- c("phenotype ID",
                                   "chromosome ID of the phenotype",
                                   "start position of the phenotype",
                                   "end position of the phenotype",
                                   "strand orientation of the phenotype",
                                   "total number of variants tested in cis",
                                   "distance between the phenotype and the tested variant",
                                   "ID of the top variant",
                                   "chromosome ID of the top variant",
                                   "start position of the top variant",
                                   "end position of the top variant",
                                   "number of degrees of freedom used to compute the P-values",
                                   "Dummy",
                                   "first parameter value of the fitted beta distribution",
                                   "second parameter value of the fitted beta distribution",
                                   "P-value of association between the phenotype and the top variant in cis",
                                   "regression slope",
                                   "empirircal P-value",
                                   "beta distribution P-value",
                                   "q-value")



ww <- cis_permutation_FDR[order(cis_permutation_FDR$`q-value`),]

ww  <- ww[c(1:30),]

library(kableExtra)

knitr::kable(ww,
             col.names = c(1:20),
             caption = "
    1. The phenotype ID
    2. The chromosome ID of the phenotype
    3. The start position of the phenotype
    4. The end position of the phenotype
    5. The strand orientation of the phenotype
    6. The total number of variants tested in cis
    7. The distance between the phenotype and the tested variant (accounting for strand orientation)
    8. The ID of the top variant
    9. The chromosome ID of the top variant
    10. The start position of the top variant
    11. The end position of the top variant
    12. The number of degrees of freedom used to compute the P-values
    13. Dummy
    14. The first parameter value of the fitted beta distribution
    15. The second parameter value of the fitted beta distribution (it also gives the effective number of independent tests in the region)
    16. The nominal P-value of association between the phenotype and the top variant in cis
    17. The corresponding regression slope
    18. The P-value of association adjusted for the number of variants tested in cis given by the direct method (i.e. empirircal P-value)
    19. The P-value of association adjusted for the number of variants tested in cis given by the fitted beta distribution.
    20. qvalue") %>% 
  kable_styling(font_size = 6,
                full_width = F,
                fixed_thead = T,
                latex_options = "scale_down") %>%landscape()

```

# Trans full pass [trans]

For _trans_-e_QTL's, nominal pass and permutation pass need to performed, these two procedures produce two different sets of outputs:

* nominal pass
  * trans_nominal_best
    * 1. Phenotype ID
    * 2. Dummy field
    * 3. Nominal P-value 
  * trans_nominal_bins
    * 1. Index
    * 2-3. Dummy fields
    * 4. Upper boundarie of the _p_-value
    * 5. Lower boundarie of the _p_-value
    * 6. Number of tests performed in the bin
  * trans_nominal_hits
    * 1. Phenotype ID
    * 2. Chromosome ID of the phenotype
    * 3. Phenotype start
    * 4. Variant ID
    * 5. Chromosome ID of the variant
    * 6. Variant physical position
    * 7. Nominal P-value
    * 8. Dummy here
    * 9. Regression slope


* permutation pass
  * trans_permutation_best
    * 1. Phenotype ID
    * 2. Dummy field
    * 3. Nominal P-value 
  * trans_permutation_bins
    * 1. Index
    * 2-3. Dummy fields
    * 4. Upper boundarie of the _p_-value
    * 5. Lower boundarie of the _p_-value
    * 6. Number of tests performed in 
  * trans_permutation_hits
    * 1. Phenotype ID
    * 2. Chromosome ID of the phenotype
    * 3. Phenotype start
    * 4. Variant ID
    * 5. Chromosome ID of the variant
    * 6. Variant physical position
    * 7. Nominal P-value
    * 8. Dummy here
    * 9. Regression slope


Then _best_ is an output that contain the top hit per phenotype, _bins_ contain all the hits that are bellow the threshold (we use the default `--threshold`=1e-5 ), then one of the outputs is the qqplot of the _p_-values obtained from both methods (Figure 11.1 B), then the FDR correction is applied on both methods, the Table 11.1 shows the 30 first hits obtained.


![trans full pass output: __A:__ p-values again the qvalues from the FDR correction. _B:_ Permutation versus nominal pass p-values.](trans1.png)




```{r echo=FALSE, message=FALSE, warning=FALSE}

Nh=read.table("C:/Users/martindi/Desktop/Master R-Training/TFM2/TFM/Results/trans/trans.nominal.hits.txt.gz", head=FALSE, stringsAsFactors=FALSE)
Nb=read.table("C:/Users/martindi/Desktop/Master R-Training/TFM2/TFM/Results/trans/trans.nominal.bins.txt.gz", head=FALSE, stringsAsFactors=FALSE)
Ph=read.table("C:/Users/martindi/Desktop/Master R-Training/TFM2/TFM/Results/trans/trans.permutation.hits.txt.gz", head=FALSE, stringsAsFactors=FALSE)
Pb=read.table("C:/Users/martindi/Desktop/Master R-Training/TFM2/TFM/Results/trans/trans.permutation.bins.txt.gz", head=FALSE, stringsAsFactors=FALSE)

#Sort best hits
Nh=Nh[order(Nh$V7), ]
Ph=Ph[order(Ph$V7), ]

#Estimate FDR
Nh$fdr=1.0
for (h in 1:nrow(Nh)) {
	Nh$fdr[h] = sum(Ph$V7 <= Nh$V7[h]) / h
}


knitr::kable(Nh[1:30,],
             col.names = c(1:10),
             caption = "30 first hist obtained from trans full pass and the FDR correction:.    
    1. Phenotype ID
    2. Phenotype chrID
    3. Phenotype start
    4. Variant ID
    5. Variant chrID
    6. Variant position
    7. Nominal P-value of association
    8. Dummy here. Field used in approximated mapping in trans
    9. Regression slope
    10. Beta p-value.") %>% 
  kable_styling(font_size = 6,
                full_width = F,
                fixed_thead = T,
                latex_options = "scale_down") %>% kableExtra::landscape()

```


# fdensity

The fdensity mode is used to check the denosity of annotations around the position of the detected _cis_-eQTL's, for this case we will use the permutation pass results. In this case also the user needs to provide a functional annotation for few Transcription Factor Binding sites file. The first step is the run the FDR correction on the _cis_ permutation pass results, then from the `.txt` a reduction, using AWK, of the number of fields that will be used for this analysis leave files with these fields:

  * 1. Chromosome ID
  * 2. Start position of the QTL
  * 3. End position of the QTL
  * 4. QTL ID
  * 5. Targeted phenotype ID (not used, can be whatever you want)
  * 6. Strand orientation; this is important, you need to specify here on which strand the QTL has been mapped to

Then after perform the `[fdensity]`analysis we get a file with:

  * 1. start position
  * 2. end position
  * 3. Bin number of annotations

Then we can plot how the number of annotations are distributed in terms of distance (Figure 12.1).

![fdensity output: Number of functional annotations from the mid point of the bin](density.png)

# fenrich

The `fenrich` program work as a complementary step of `fdensity`, this functionality es to check if _cis_-eQTL's are falling more often that it would do by chance in a functional annotation, to commit this QTLtools make a list of all the annotations close to a locus (1 Mb range),then if we assume the distribution of the of the _p_-values is non-uniform, due the existence of a QTL's in that range,this analysis consist in take a QTL and make a list of the phenotypes around (1Mb), then for $X$ phenotypes there is a list of $X$ annotations, for each annotation there is a list of $Y$ significant variants that overlap an annotation, with this a frequency of variants falling in an annotation can be calculated ($Y/X$), the output of QTLools is a table that gives this frequency as follow:


+-----------------------------------------+------------+
|                                         |            |
+=========================================+============+
| observed number of QTLs                 | 8909.0000  |
| falling within the                      |            |
| functional annotatio                    |            |
+-----------------------------------------+------------+
| total number of QTLs                    | 10774.0000 |
+-----------------------------------------+------------+
| mean expected number of                 | 8763.3000  |
| QTLs falling within the                 |            |
| functional annotations.                 |            |
+-----------------------------------------+------------+
| standard deviation of the               | 37.9972    |
| expected number of QTLs                 |            |
| falling within the functional           |            |
|  annotations.                           |            |
+-----------------------------------------+------------+

On the Figure 13.1 (A) we can see how variants fall on annotations regions for the case of the chromosome 22, then if we zooming on a region with significant _cis_ eQTL's we can see how the _p_-values for an specific phenotype get out of the rest of the groups (Figure 13.1 B) and how the ranges for the values of this phenotype also change (Figure 13.1 C), the opsite case for a non hit location is showed on the Figure 13.1 D and F.

![fenrich output: __A:__ The _p_-values and the location of the variants for the whole set on the chromosome 22, the vertical grey lines represent the location of a phenotype. __B__ and __C:__ in a region of 1 Mb where we have a _cis_-eQTL ,__B__ is showing how the _p_-values by phenotype (dots colored) and the possition of the variant and __C__ a boxplot of the _p_-values for the diferent phenotype. __D__ and __F:__ a region (1 Mb) without _cis_-eQTL hits, ,__D__ is showing how the _p_-values by phenotype (dots colored) and the possition of the variant and __E__ a boxplot of the _p_-values for the diferent phenotype](fenrich1.png)


```{r eval=FALSE, fig.height=12, fig.width=16, message=FALSE, warning=FALSE, include=FALSE}

library(readr)


D <- read_table2("Results/fenrich/enrichement.QTL.in.TF.txt", 
    col_names = FALSE)

#colnames(D) <- c("observed number of QTLs falling within the functional annotations",             "total number of QTLs",                       "mean expected number of QTLs falling within the functional annotations (across multiple permutations, see below)",                       "standard deviation of the expected number of QTLs falling within the functional annotations (across multiple permutations, see below)",                       "Dummy1",                       "Dummy2",                       "Dummy3",                       "Dummy4")

knitr::kable(t(D[,1:4]))
fisher.test(matrix(c(D$X1, D$X2, round(D$X3), D$X2), ncol=2))

ma <- matrix(c(1,1,2,3,4,5), 
             byrow = T,
             ncol = 2,
             nrow = 3)

layout(ma)

plot(-log10(cis_nominals_FDR$`nominal P-value`)
     ~cis_nominals_FDR$`start position of the variant`,
     pch = 16,
     cex = 0.7,
     ylab = "-log_10 p-value",
     xlab = "variant possition")

abline(v=cis_nominals_FDR$`start position of the phenotype`,
                           lty = 2,
                           col = "lightgray")
legend("topleft", c("A"), cex = 1.5,bty = "n")




poss = 42475695 # this is the position of the main cis_eQTL using nominal pass

p1 <- poss + 500000
p2 <- poss - 500000

pes <- seq(p2, p1)

sub_fenrich <- subset(cis_nominals_FDR, cis_nominals_FDR$`start position of the phenotype` %in% pes)


ctr_names <- sub_fenrich$`phenotype ID`
plot(sub_fenrich$`start position of the variant`,
     -log10(sub_fenrich$`nominal P-value`),
     col = as.numeric(gsub("[ENSG]", " ", ctr_names)),
     pch = 16,
     ylab = expression("-log_10 p-value"),
     xlab = "variant possition",
     cex = 0.8,
     ylim = c(0,100))
legend("topleft", c("B"), cex = 1.5,bty = "n")

boxplot(-log10(sub_fenrich$`nominal P-value`)~sub_fenrich$`phenotype ID`,
     ylim = c(0,100),
     ylab = "-log_10 p-value",
     ylab = "phenotype",
     cex.lab = 0.8)
legend("topleft", c("C"), cex = 1.5,bty = "n")
stripchart(-log10(sub_fenrich$`nominal P-value`)~sub_fenrich$`phenotype ID`, vertical = TRUE, 
    method = "jitter", add = TRUE, pch = 20, col = 'purple')

poss2 = 21245502  # this is the position of the main cis_eQTL using nominal pass

r1 <- poss2 + 500000
r2 <- poss2 - 500000

pes2 <- seq(r2, r1)

sub_fenrich2 <- subset(cis_nominals_FDR, cis_nominals_FDR$`start position of the phenotype` %in% pes2)

ctr_names2 <- sub_fenrich2$`phenotype ID`

plot(sub_fenrich2$`start position of the variant`,
     -log10(sub_fenrich2$`nominal P-value`),
     col = as.numeric(gsub("[ENSG]", " ", ctr_names2)),
     pch = 16,
     ylab = "-log_10 p-value",
     xlab = "variant possition",
     cex = 0.8,
     xlim = c(r2+1000,r1+1000),
     ylim = c(0,100))
legend("topleft", c("D"), cex = 1.5,bty = "n")
boxplot(-log10(sub_fenrich2$`nominal P-value`)~sub_fenrich2$`phenotype ID`,
     ylim = c(0,100),
     ylab = "-log_10 p-value",
     ylab = "phenotype",
     cex.lab = 0.8)
legend("topleft", c("E"), cex = 1.5,bty = "n")
stripchart(-log10(sub_fenrich2$`nominal P-value`)~sub_fenrich2$`phenotype ID`, vertical = TRUE, 
    method = "jitter", add = TRUE, pch = 20, col = 'blue')



```


# GWAS hits colocalization [rtc]

The RTC analysis, Regulatory Trait Concordance [@Nica2010], is the last step for this pipeline, the idea of this analysis is to 

$$RTC=\frac{N_{SNPs}-Rank_{GWAS \enspace SNP}}{N_{SNPs}}$$

![rtc output:]()





\pagebreak

# Glossary

* __BAM (_file format_):__  Binary Alignment Map is a type of row data format of genome sequencing, it consist on a representation without losses of the Sequence Alignment  Map-files (SAM) [@Li2009].

* __BED (_file format_):__ BED file, Browser Extensive Data, develop by the Human Genome Project [@Kent2002], is a text format separated by spaces or tabs that contain genomic regions a coordinates (first 3 colums are: chrom, chromStart and chromEnd) with annotations associated, is one of the mos common type of format in bioinformatics, the advantage of having these 3 coordinates helps on data manipulation and optimaze computation timing.

* __GTF (_file format_):__ The GTF, General Feature Format,it use one line per feature using 9 columns, the file is separated by tabs and each line should have an empty value denoted by ".". the fields for this format are:

  * seqname
  * source
  * start
  * end
  * score
  * strand
  * frane
  * attribute

* __GWAS:__ 

* __Index:__ 

* __Linkage Disequilibrium (LD):__ 

* __Pipeline:__

* __QTL:__ 

* __RPKM:__

* __SAM (_file format_):__

* __SNV:__ 

* __SNP:__
