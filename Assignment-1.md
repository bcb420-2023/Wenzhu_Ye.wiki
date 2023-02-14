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

## find expression dataset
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

### Clean the data and map to HUGO symbols
sss
### Apply Normalization
sss
### Interpret, and document
sss
## Conclusion
I successfully set up my account, and start to get more familiar with docker. Looking forward to the rest of the course!