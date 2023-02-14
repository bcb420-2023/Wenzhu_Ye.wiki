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






### Clean the data and map to HUGO symbols
sss
### Apply Normalization
sss
### Interpret, and document
sss
## Conclusion
I successfully set up my account, and start to get more familiar with docker. Looking forward to the rest of the course!

## Reference
https://www.oncotarget.com/article/6922/text/#bib3