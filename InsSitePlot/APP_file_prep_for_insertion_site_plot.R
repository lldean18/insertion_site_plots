######################################
# prep files for insertion site plot #
######################################

#### read in the files ####

#fasta_file = "GCF_000750555.1_ASM75055v1_genomic.fna"
#fasta_file = "323630L_Photorhabduskhanii.fna"
read.fasta <- function(fasta_file) {
  
  # read in assembly file
  assembly <- readLines(fasta_file)
  
  # Find the chromosome headers
  header_lines <- grep("^>", assembly)
  # Extract chromosome names (removing > and any description after the first space)
  chromosome_names <- sub("^>([^[:space:]]+).*", "\\1", assembly[header_lines])
  
  # Calculate sequence lengths, accounting for sequences split over multiple lines
  chromosome_lengths <- integer(length(header_lines))
  for (i in seq_along(header_lines)) {
    start <- header_lines[i] + 1
    end <- if (i < length(header_lines)) header_lines[i + 1] - 1 else length(assembly)
    
    chromosome_lengths[i] <- sum(nchar(assembly[start:end]))
  }
  
  # Create the data frame
  genome_positions <- data.frame(
    chromosome = rep(chromosome_names, chromosome_lengths),
    position = unlist(lapply(chromosome_lengths, seq_len), use.names = FALSE))
  
  # tidy up
  #rm(assembly, chromosome_lengths, chromosome_names, end, start, header_lines, i)
  return(genome_positions)
  
}
#genome_positions <- read.fasta(fasta_file)

#gff_file = "GCF_000750555.1_ASM75055v1_genomic.gff"
#gff_file = "323630L_Photorhabduskhanii.gff"
read.gff <- function(gff_file, chr, st, en) {
  
  # read in the file
  gff_lines <- readLines(gff_file) # read each line separately
  fasta_start <- grep("^##FASTA", gff_lines) # Find the start of the FASTA section
  if (length(fasta_start) > 0) {
    gff_lines <- gff_lines[seq_len(fasta_start[1] - 1)] # Remove the FASTA section if present
  }
  gff <- read.table(text = gff_lines, sep = "\t", header = FALSE, comment.char = "#",
                    stringsAsFactors = FALSE) # Read the annotation into a data frame
  colnames(gff) <- c("chromosome","source","feature_type","start","end","score",
                     "strand","phase","attributes") # Assign column names
  
  # remove columns containing the whole contigs as regions
  gff <- filter(gff, feature_type != "region")
  
  # extract feature names and ID's
  gff$feature_name <- "Unknown"
  gff$feature_name <- ifelse(grepl("gene=", gff$attributes),
                             sub(".*gene=([^;]+).*", "\\1", gff$attributes),
                             ifelse(grepl("Name=", gff$attributes),
                                    sub(".*Name=([^;]+).*", "\\1", gff$attributes),
                                    sub(".*ID=([^;]+).*", "\\1", gff$attributes)))
  #any(grepl("Unknown", gff$feature_name)) # check if any unknowns remain
  
  gff$feature_ID <- "Unknown"
  gff$feature_ID <- ifelse(grepl("ID=", gff$attributes),
                           sub(".*ID=([^;]+).*", "\\1", gff$attributes),
                           gff$feature_ID)
  #any(grepl("Unknown", gff$feature_ID)) # check if any unknowns remain
  
  # rename columns to match
  names(gff)[names(gff) == "strand"] <- "feature_strand"
  names(gff)[names(gff) == "phase"] <- "feature_phase"
  
  # filter only to the region of interest
  gff <- dplyr::filter(gff, chromosome == chr & start >= st & end <= en)
  
  return(gff)
  
}
#gff <- read.gff(gff_file)
#gff <- read.gff(gff_file, "contig_1", 4000, 10000)

#insertions <- read.table("BWtacXpress1_EKDL260002324-1A_23GK55LT4_L5_1.fq.gz.NZ_CP009273.1.insert_site_plot.gz")
#insertions <- read.table("combined.insert_site_plot.gz")

# function to read in a embl file instead and get the fasta info
#embl_file = "example_data/ecoli/GCA_000750555.1.embl"
read.embl.fasta <- function(embl_file) {
  lines <- readLines(embl_file, warn = FALSE)
  
  positions <- list()
  record_id <- NULL
  in_sequence <- FALSE
  sequence_length <- 0L
  
  save_record <- function(id, length) {
    if (is.null(id) || length == 0L) return(NULL)
    
    data.frame(
      chromosome = id,
      position = seq_len(length),
      stringsAsFactors = FALSE
    )
  }
  
  for (line in lines) {
    if (startsWith(line, "ID")) {
      if (in_sequence) {
        record <- save_record(record_id, sequence_length)
        if (!is.null(record)) positions[[length(positions) + 1L]] <- record
      }
      
      record_id <- sub("^ID[[:space:]]+([^;[:space:]]+).*", "\\1", line)
      in_sequence <- FALSE
      sequence_length <- 0L
      
    } else if (startsWith(line, "SQ")) {
      in_sequence <- TRUE
      
    } else if (identical(trimws(line), "//")) {
      if (in_sequence) {
        record <- save_record(record_id, sequence_length)
        if (!is.null(record)) positions[[length(positions) + 1L]] <- record
      }
      
      record_id <- NULL
      in_sequence <- FALSE
      sequence_length <- 0L
      
    } else if (in_sequence) {
      # EMBL sequence lines contain bases followed by a base count.
      bases <- gsub("[^A-Za-z]", "", line)
      sequence_length <- sequence_length + nchar(bases)
    }
  }
  
  if (in_sequence) {
    record <- save_record(record_id, sequence_length)
    if (!is.null(record)) positions[[length(positions) + 1L]] <- record
  }
  
  if (!length(positions)) {
    return(data.frame(chromosome = character(), position = integer()))
  }
  
  do.call(rbind, positions)
}
#test_embl <- read.embl.fasta(embl_file)

# function to read in a embl file instead and get the gff info
#embl_file = "example_data/ecoli/GCA_000750555.1.embl"
read.embl.gff <- function(embl_file, chr, st, en) {
  lines <- readLines(embl_file, warn = FALSE)
  
  features <- list()
  record_id <- NULL
  current <- NULL
  
  save_feature <- function(feature, id) {
    if (is.null(feature) || is.null(id)) return(NULL)
    
    location <- gsub("[[:space:]]", "", feature$location)
    strand <- "+"
    
    if (grepl("^complement\\(", location)) {
      strand <- "-"
      location <- sub("^complement\\((.*)\\)$", "\\1", location)
    }
    
    # Skip locations that represent multiple intervals.
    if (grepl("^(join|order)\\(", location)) return(NULL)
    
    location <- gsub("[<>]", "", location)
    bounds <- regmatches(
      location,
      regexec("^([0-9]+)(\\.\\.([0-9]+))?$", location)
    )[[1]]
    
    if (!length(bounds)) return(NULL)
    
    feature_start <- as.integer(bounds[2])
    feature_end <- if (nzchar(bounds[4])) as.integer(bounds[4]) else feature_start
    
    get_qualifier <- function(name) {
      hits <- grep(paste0("^/", name, "="), feature$qualifiers, value = TRUE)
      if (!length(hits)) return(NA_character_)
      
      value <- sub(paste0("^/", name, "="), "", hits[1])
      value <- sub('^"', "", value)
      sub('"$', "", value)
    }
    
    feature_name <- get_qualifier("gene")
    if (is.na(feature_name)) feature_name <- get_qualifier("locus_tag")
    if (is.na(feature_name)) feature_name <- get_qualifier("product")
    if (is.na(feature_name)) feature_name <- get_qualifier("Name")
    if (is.na(feature_name)) feature_name <- "Unknown"
    
    feature_id <- get_qualifier("locus_tag")
    if (is.na(feature_id)) feature_id <- get_qualifier("ID")
    if (is.na(feature_id)) feature_id <- "Unknown"
    
    data.frame(
      chromosome = id,
      source = "EMBL",
      feature_type = feature$type,
      start = feature_start,
      end = feature_end,
      score = NA_character_,
      feature_strand = strand,
      feature_phase = NA_character_,
      attributes = paste(feature$qualifiers, collapse = ";"),
      feature_name = feature_name,
      feature_ID = feature_id,
      stringsAsFactors = FALSE
    )
  }
  
  for (line in lines) {
    if (startsWith(line, "ID")) {
      record_id <- sub("^ID[[:space:]]+([^;[:space:]]+).*", "\\1", line)
    }
    
    if (startsWith(line, "FT")) {
      content <- trimws(sub("^FT[[:space:]]*", "", line))
      
      # A feature key and location start a feature record.
      if (grepl("^[[:alnum:]_]+[[:space:]]+", content) &&
          !startsWith(content, "/")) {
        saved <- save_feature(current, record_id)
        if (!is.null(saved)) features[[length(features) + 1L]] <- saved
        
        parts <- strsplit(content, "[[:space:]]+", perl = TRUE)[[1]]
        current <- list(
          type = parts[1],
          location = paste(parts[-1], collapse = ""),
          qualifiers = character()
        )
        
      } else if (!is.null(current)) {
        if (startsWith(content, "/")) {
          current$qualifiers <- c(current$qualifiers, content)
        } else if (length(current$qualifiers)) {
          last <- length(current$qualifiers)
          current$qualifiers[last] <- paste(current$qualifiers[last], content)
        } else {
          current$location <- paste0(current$location, content)
        }
      }
    } else if (startsWith(line, "SQ")) {
      saved <- save_feature(current, record_id)
      if (!is.null(saved)) features[[length(features) + 1L]] <- saved
      current <- NULL
    }
  }
  
  saved <- save_feature(current, record_id)
  if (!is.null(saved)) features[[length(features) + 1L]] <- saved
  
  if (!length(features)) {
    return(data.frame(
      chromosome = character(), source = character(),
      feature_type = character(), start = integer(), end = integer(),
      score = character(), feature_strand = character(),
      feature_phase = character(), attributes = character(),
      feature_name = character(), feature_ID = character()
    ))
  }
  
  gff <- do.call(rbind, features)
  
  # Omit the source feature, which describes the whole record.
  gff <- gff[gff$feature_type != "source", , drop = FALSE]
  
  # Apply the selected region filter.
  gff <- dplyr::filter(
    gff,
    chromosome == chr & start >= st & end <= en
  )
  
  gff
}
#test_embl <- read.embl.gff(embl_file, "CP009273", 10000, 20000 )

#####################################################
########## TRYING TO USE LESS MEMORY ################
### process insertion sites only then filter
prep_insertion_sites <- function(genome_positions, insertions, chr, st, en) {
  
  # Merge the assembly and insertion site info
  insertion_sites <- cbind(genome_positions, insertions)
  colnames(insertion_sites) <- c("chromosome","position","fwd_insertions","rev_insertions")
  
  # filter the insertion sites to the region of interest
  insertion_sites_flt <- dplyr::filter(insertion_sites, chromosome == chr & position >= st & position <= en)
  
  return(insertion_sites_flt)
  
}

# testing
#test <- prep_insertion_sites(genome_positions, insertions, "contig_1", 4000, 10000)

### process the files ###
prep_insertion_files <- function(insertion_sites, gff) {
  
  # Convert to data.table
  insertion_sites_dt <- data.table::as.data.table(insertion_sites)
  gff_dt <- data.table::as.data.table(gff)
  
  # Preserve original row numbers
  insertion_sites_dt[, site_id := .I]
  gff_dt[, annotation_id := .I]
  
  # Represent insertion sites as single-base intervals
  insertion_sites_dt[, `:=`(
    start = position,
    end = position
  )]
  
  # Keep the required GFF columns
  gff_dt <- gff_dt[, .(
    chromosome,
    start,
    end,
    annotation_id,
    feature_name,
    feature_ID,
    feature_strand,
    feature_type,
    feature_phase
  )]
  
  # Index the GFF annotations
  data.table::setkey(gff_dt, chromosome, start, end)
  
  # Find overlaps between insertion sites and GFF annotations
  overlaps <- data.table::foverlaps(
    insertion_sites_dt,
    gff_dt,
    by.x = c("chromosome", "start", "end"),
    by.y = c("chromosome", "start", "end"),
    type = "within",
    nomatch = NA
  )
  
  # Select the last matching annotation for each insertion site
  # Keep all overlapping annotations, preserving NA values
  annotations <- overlaps[
    !is.na(annotation_id),
    .(
      site_id,
      feature_name,
      feature_ID,
      feature_strand,
      feature_type,
      feature_phase
    )
  ]
  
  # Join annotations to the original insertion site information
  insertion_sites_annotated <- merge(
    data.table::as.data.table(insertion_sites)[, .(site_id = .I, .SD)],
    annotations,
    by = "site_id",
    all.x = TRUE,
    sort = FALSE,
    suffixes = c("", "_annotation")
  )
  
  # Convert back to a data.frame if desired
  insertion_sites_annotated <- as.data.frame(insertion_sites_annotated)
  
  # get rid of the additional string in column names
  insertion_sites_annotated <- insertion_sites_annotated %>% rename_with(~str_remove(., '.SD.'))
  
  return(insertion_sites_annotated)
  
}

# testing
#test2 <- prep_insertion_files(test, gff)

#####################################################








# ### process the files ###
# prep_insertion_files <- function(genome_positions, gff, insertions) {
#   
#   # Merge the assembly and insertion site info
#   insertion_sites <- cbind(genome_positions, insertions)
#   colnames(insertion_sites) <- c("chromosome","position","fwd_insertions","rev_insertions")
#   
#   # Convert to data.table
#   insertion_sites_dt <- data.table::as.data.table(insertion_sites)
#   gff_dt <- data.table::as.data.table(gff)
#   
#   # Preserve original row numbers
#   insertion_sites_dt[, site_id := .I]
#   gff_dt[, annotation_id := .I]
#   
#   # Represent insertion sites as single-base intervals
#   insertion_sites_dt[, `:=`(
#     start = position,
#     end = position
#   )]
#   
#   # Keep the required GFF columns
#   gff_dt <- gff_dt[, .(
#     chromosome,
#     start,
#     end,
#     annotation_id,
#     feature_name,
#     feature_ID,
#     feature_strand,
#     feature_type,
#     feature_phase
#   )]
#   
#   # Index the GFF annotations
#   data.table::setkey(gff_dt, chromosome, start, end)
#   
#   # Find overlaps between insertion sites and GFF annotations
#   overlaps <- data.table::foverlaps(
#     insertion_sites_dt,
#     gff_dt,
#     by.x = c("chromosome", "start", "end"),
#     by.y = c("chromosome", "start", "end"),
#     type = "within",
#     nomatch = NA
#   )
#   
#   # Select the last matching annotation for each insertion site
#   # Keep all overlapping annotations, preserving NA values
#   annotations <- overlaps[
#     !is.na(annotation_id),
#     .(
#       site_id,
#       feature_name,
#       feature_ID,
#       feature_strand,
#       feature_type,
#       feature_phase
#     )
#   ]
#   
#   # Join annotations to the original insertion site information
#   insertion_sites_annotated <- merge(
#     data.table::as.data.table(insertion_sites)[, .(site_id = .I, .SD)],
#     annotations,
#     by = "site_id",
#     all.x = TRUE,
#     sort = FALSE,
#     suffixes = c("", "_annotation")
#   )
#   
#   # Convert back to a data.frame if desired
#   insertion_sites_annotated <- as.data.frame(insertion_sites_annotated)
#   
#   # get rid of the additional string in column names
#   insertion_sites_annotated <- insertion_sites_annotated %>% rename_with(~str_remove(., '.SD.'))
#   
#   return(insertion_sites_annotated)
#   
# }
#insertion_sites_annotated <- prep_insertion_files(genome_positions, gff, insertions)



