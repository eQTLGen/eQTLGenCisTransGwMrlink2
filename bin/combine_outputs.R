#!/usr/bin/env Rscript

library(duckdbfs)
library(data.table)
library(tidyverse)
library(argparse)

parser <- ArgumentParser(description = "Take all the parquet files from the folder and make into combined gzipped file.")

parser$add_argument("--folder",
  metavar = "file", type = "character",
  help = "Folder with MRLink2 files."
)

args <- parser$parse_args()

print(args)

and <- duckdbfs::open_dataset(args$folder)

and <- and %>%
    collect() %>%
    as.data.table()

fwrite(and, "combined_results.txt.gz")

