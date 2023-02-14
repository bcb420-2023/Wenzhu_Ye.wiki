## Date and Time
* Feb.1.2023
* Estimated duration: 6 hours
* Actual duration: 
## Objective
Select an expression dataset that is of interest, and clean the data for future analysis.
## Progress
### Select an Expression Data Set
There are lots of different topics that I am interested in at first, including different cancers: Lung adenocarcinoma(LUAD), Hepatocellular carcinoma(HCC), and breast cancer. So I perform a GEO Query search using all of those terms. Before is the example code I used for breast cancer(Notice similar code is also used for the other two cancers but with different title name)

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

The code I used:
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

The code I use:
```
summarized_gene_counts <- sort(table(raw_data_hig$Ensembl_ID),decreasing = TRUE)
kable(summarized_gene_counts[which(summarized_gene_counts>1)[1:10]],format = "html")
```

The result shows that there are no duplicates in our sample, thus, no gene is filtered out in this step.


### Map to HUGO symbols
### Apply Normalization
sss
### Interpret, and document
sss
## Conclusion
I successfully set up my account, and start to get more familiar with docker. Looking forward to the rest of the course!

## Reference
https://www.oncotarget.com/article/6922/text/#bib3