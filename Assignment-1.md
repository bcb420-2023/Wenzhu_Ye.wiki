## Date and Time
* Feb.1.2023
* Estimated duration: 6 Hours
* Actual duration: 20 Hours
## Objective
Select an expression dataset that is of interest, and clean the data for future analysis.
## Progress
### Select an Expression Data Set
There are lots of different topics that I am interested in at first, including different cancers: Lung adenocarcinoma(LUAD), Hepatocellular carcinoma(HCC), and breast cancer. So I perform a GEO Query search using all of those terms. Before is the example code I used for breast cancer(Notice similar code is also used for the other two cancers but with different title name)

**Code:**
```
library(GEOmetadb)

# find expression dataset
getSQLiteFiles <-
  function(destdir=getwd(),destfile='GEOmetadb.sqlite.gz',type='full') {
    localfile <- file.path(destdir,destfile)
    if(type == 'full') {
      url_geo = "https://gbnci.cancer.gov/geo/GEOmetadb.sqlite.gz"
    } else {
      url_geo = "https://gbnci.cancer.gov/geo/GEOmetadb_demo.sqlite.gz"
    }
    
    
    download.file(url_geo, destfile=localfile,mode='wb')
    cat('Unzipping...\n')
    gunzip(localfile,overwrite=TRUE)
    unzippedlocalfile <- gsub('[.]gz$','',localfile)
    con <- dbConnect(SQLite(),unzippedlocalfile)
    dat <- dbGetQuery(con,'select * from metaInfo')
    dbDisconnect(con)
    cat("Metadata associate with downloaded file:\n")
    print(dat)
    return(unzippedlocalfile)
  }

# connect to GEO
file.info('GEOmetadb.sqlite')
con <- dbConnect(SQLite(),'GEOmetadb.sqlite')
geo_tables <- dbListTables(con)

sql <- paste("SELECT DISTINCT gse.title,gse.gse, gpl.title,",
             " gse.submission_date",
             "FROM",
             "  gse JOIN gse_gpl ON gse_gpl.gse=gse.gse",
             "  JOIN gpl ON gse_gpl.gpl=gpl.gpl",
             "WHERE",
             "  gse.submission_date > '2015-01-01' AND",
             "  gse.title LIKE '%breast cancer%' AND ",
             "  gpl.organism LIKE '%Homo sapiens%' AND",
             "  gpl.technology LIKE '%high-throughput seq%' "
             ,sep=" ")
rs <- dbGetQuery(con,sql)
```

Now I have all my wanted result stored in rs, and I browse through rs and select my wanted GEO dataset. 

The citeria I used to select the dataset:
- must have raw count data
- must have more than 6 replicate
- good coverage
- contain control and experiment group
- published in the last 10 years and human sample(addressed when searching)
- RNAseq or microarray data(addressed when searching)

With all the citeria, I choose the dataset [GSE75168](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75168).  
The data was provided by Messier TL et al(*Messier et al, 2015*), and target methlyation and acethylation of histone H3 lysine 4 correlation wiht breast cancer subtypes. Using a genome-wide ChIP-Seq approach, the data provide raw genomic count data of three human mammary cell lines: normal-like subtype (MCF10A), and two cancer subtypes: luminal(MCF7) and basal-like metastatic (MDA-MB-231). 

### Clean the data
The data is prepared by Illumina HiSeq 1500, and the initial coverage of my data is 20575 genes with 3 replicates per 3 cell line. There are two steps I used to clean the data: filtering out the low-count gene and checking duplicate genes. 

#### Filtering out the low-count gene

Since there are 3 replicates per cell line, we need to filter out genes that don't have 3 reads per million in each cell line. 

**Code:**
```
cpms = cpm(raw_data[,2:10])
rownames(cpms) <- raw_data[,1]
keep = rowSums(cpms >1) >= 3
raw_data_hig = raw_data[keep,]
rownames(raw_data_hig) <- raw_data_hig[,1]
```

After eliminating the low-count genes, I filtered out 6729 genes in total.

#### Checking duplicate genes

To prevent the case of one gene appear more than once in my dataset, I check whether there are replicates in my data. 

**Code:**
```
summarized_gene_counts <- sort(table(raw_data_hig$Ensembl_ID),decreasing = TRUE)
kable(summarized_gene_counts[which(summarized_gene_counts>1)[1:10]],format = "html")
```

The result shows that there are no duplicates in our sample, thus, no gene is filtered out in this step.


### Map to HUGO symbols

Because our data only have the Ensembl ID, we need to map Ensembl ID to the corresponding HUGO gene symbol. My strategy is to get a table of conversions and join the table with my data. 

**Code:**
```
ensembl <- useMart("ENSEMBL_MART_ENSEMBL")

ensembl = useDataset("hsapiens_gene_ensembl",mart=ensembl)
id_conversion <- getBM(attributes = c("ensembl_gene_id_version","hgnc_symbol"),
                         filters = c("ensembl_gene_id_version"),
                         values = raw_data_hig$Ensembl_ID,
                         mart = ensembl)
kable(id_conversion[1:10,], format = "html")
```

However, I only get about ~10% match. After investigating, I found the major reason is due to the fact that my Ensembl ID contains version numbers, which decreases the number of genes matched. I think if I use only the Ensembl ID without the version number will increase the percent match. Also, since my data published in 2015, the Ensembl ID my data used should not map to the gene symbol using the latest version of conversion. Thus, I went over the paper and find the version version they used, which is Ensembl 77(published on 2014 Oct).
Combine the above factors, I remap the Emsembl ID to the gene symbol.

**Code:**
```
ensembl <- useMart("ENSEMBL_MART_ENSEMBL", host="https://oct2014.archive.ensembl.org")

ensembl = useDataset("hsapiens_gene_ensembl",mart=ensembl)
raw_data_hig <- raw_data_hig %>% tidyr::separate(Ensembl_ID, c("id", "version"), "\\.")
id_conversion <- getBM(attributes = c("ensembl_gene_id","hgnc_symbol"),
                         filters = c("ensembl_gene_id"),
                         values = raw_data_hig$id,
                         mart = ensembl)
kable(id_conversion[1:10,], format = "html")
```

With the new code, I get a much better result, which is about ~99% match. The only three genes that did not map successfully are ambiguous, alignment not unique, and no feature, which we will ignore at this phase.

### Apply Normalization
In our data, the deregulated genes and the non-deregulated genes do not have similar behaviors, but the total expression is the same. Also, according to the paper, the experimental design and condition are similar and the cell amount is the same for each sample. Thus, with the above assumptions, we will use the normalize method of total count normalization.

**Code:**
```
filtered_data_matrix <- as.matrix(raw_data_hig_annot[,4:12])
rownames(filtered_data_matrix) <- raw_data_hig_annot$hgnc_symbol
d = DGEList(counts=filtered_data_matrix, group=sample_group$cell_line)
nf <- calcNormFactors(d)
normalzied_data_annon <- cpm(nf)
```

I compare the pre-normalization and post-normalization boxplots and density plots. By comparing the pre-normalization and post-normalization data distribution, we can observe that there are fewer variances within the data. From the box plot, the post-normalization median for each sample are closer to the total median line and the data is less dispersed compared to the pre-normalization. A similar trend is also observed from the density plot. 

MDS plot, BCV plot, and Mean-Variance plot also indicate that the variance is small within each cell line between replicates. 

With the normalized data and conclusion I draw from the plot comparison, I know my data now is ready to be analyzed. 

### Final product
In the end, after cleaning the raw data, I eliminate a total of 6297 genes. The total coverage I have right now is 14278 genes, which is about ~69% coverage. Moreover, I summarized the details and rationale in my report.

## Conclusion
I successfully select my dataset, clean the raw data, map Ensembl ID to the corresponding HUGO gene symbol, normalized data, and valid my data's quality with different plots, thus, I am confident in my raw data preparation process and ready to carry out next step analysis on gene differential expression.

## Reference
https://www.oncotarget.com/article/6922/text/#bib3

Ruth Isserlin, Course Lectures (2022)