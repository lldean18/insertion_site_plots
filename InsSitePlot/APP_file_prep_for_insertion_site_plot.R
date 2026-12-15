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

# function to read in a embl file instead
#embl_file = "example_data/ecoli/GCA_000750555.1.embl"
read.embl <- function(embl_file, chr = NULL, st = NULL, en = NULL) {
  embl_lines <- readLines(embl_file, warn = FALSE)
  
  # Parse the FT feature table, one record at a time.
  feature_rows <- list()
  record_id <- NULL
  current_feature <- NULL
  
  save_feature <- function(feature, record_id) {
    if (is.null(feature)) return(NULL)
    
    location <- gsub("[[:space:]]", "", feature$location)
    
    # Support simple intervals, single positions, and complement(...).
    strand <- "+"
    if (grepl("^complement\\(", location)) {
      strand <- "-"
      location <- sub("^complement\\((.*)\\)$", "\\1", location)
    }
    
    # Compound locations require splitting one feature into multiple intervals.
    if (grepl("^(join|order)\\(", location)) return(NULL)
    
    location <- gsub("[<>]", "", location)
    bounds <- regmatches(location, regexec("^([0-9]+)(\\.\\.([0-9]+))?$", location))[[1]]
    if (length(bounds) == 0) return(NULL)
    
    start <- as.integer(bounds[2])
    end <- if (nzchar(bounds[4])) as.integer(bounds[4]) else start
    
    qualifiers <- feature$qualifiers
    qualifier_value <- function(name) {
      hits <- grep(paste0("^/", name, "="), qualifiers, value = TRUE)
      if (!length(hits)) return(NA_character_)
      sub(paste0("^/", name, "=\"?"), "", hits[1]) |>
        sub("\"$", "", x = _)
    }
    
    gene <- qualifier_value("gene")
    name <- qualifier_value("locus_tag")
    if (is.na(name)) name <- qualifier_value("product")
    if (is.na(name)) name <- qualifier_value("Name")
    
    feature_id <- qualifier_value("locus_tag")
    if (is.na(feature_id)) feature_id <- qualifier_value("ID")
    if (is.na(feature_id)) feature_id <- "Unknown"
    
    if (is.na(gene)) gene <- name
    if (is.na(gene)) gene <- feature_id
    if (is.na(gene)) gene <- "Unknown"
    
    # EMBL does not provide a direct equivalent of GFF phase.
    data.frame(
      chromosome = record_id,
      source = "EMBL",
      feature_type = feature$type,
      start = start,
      end = end,
      score = NA_character_,
      feature_strand = strand,
      feature_phase = NA_character_,
      attributes = paste(qualifiers, collapse = ";"),
      feature_name = gene,
      feature_ID = feature_id,
      stringsAsFactors = FALSE
    )
  }
  
  for (line in embl_lines) {
    if (startsWith(line, "ID")) {
      # The first token after ID is the record name.
      record_id <- sub("^ID[[:space:]]+([^;[:space:]]+).*", "\\1", line)
    }
    
    if (startsWith(line, "FT")) {
      content <- trimws(sub("^FT[[:space:]]*", "", line))
      
      # A feature-key line has a key followed by a location.
      if (grepl("^[[:alnum:]_]+[[:space:]]+", content) &&
          !startsWith(content, "/")) {
        saved <- save_feature(current_feature, record_id)
        if (!is.null(saved)) feature_rows[[length(feature_rows) + 1]] <- saved
        
        parts <- strsplit(content, "[[:space:]]+", perl = TRUE)[[1]]
        current_feature <- list(
          type = parts[1],
          location = paste(parts[-1], collapse = ""),
          qualifiers = character()
        )
      } else if (!is.null(current_feature)) {
        if (startsWith(content, "/")) {
          current_feature$qualifiers <- c(current_feature$qualifiers, content)
        } else if (length(current_feature$qualifiers)) {
          # Continue a multi-line qualifier value.
          current_feature$qualifiers[length(current_feature$qualifiers)] <-
            paste(current_feature$qualifiers[length(current_feature$qualifiers)], content)
        } else {
          # Continue a multi-line location.
          current_feature$location <- paste0(current_feature$location, content)
        }
      }
    } else if (startsWith(line, "SQ")) {
      saved <- save_feature(current_feature, record_id)
      if (!is.null(saved)) feature_rows[[length(feature_rows) + 1]] <- saved
      current_feature <- NULL
    }
  }
  
  saved <- save_feature(current_feature, record_id)
  if (!is.null(saved)) feature_rows[[length(feature_rows) + 1]] <- saved
  
  # Read each record's sequence between SQ and //.
  genome_rows <- list()
  active_record <- NULL
  sequence_parts <- character()
  
  flush_sequence <- function(record, parts) {
    if (is.null(record) || !length(parts)) return(NULL)
    sequence <- paste(parts, collapse = "")
    data.frame(
      chromosome = record,
      position = seq_len(nchar(sequence)),
      stringsAsFactors = FALSE
    )
  }
  
  for (line in embl_lines) {
    if (startsWith(line, "ID")) {
      if (!is.null(active_record)) {
        row <- flush_sequence(active_record, sequence_parts)
        if (!is.null(row)) genome_rows[[length(genome_rows) + 1]] <- row
      }
      active_record <- sub("^ID[[:space:]]+([^;[:space:]]+).*", "\\1", line)
      sequence_parts <- character()
    } else if (startsWith(line, "SQ")) {
      sequence_parts <- character()
    } else if (identical(trimws(line), "//")) {
      row <- flush_sequence(active_record, sequence_parts)
      if (!is.null(row)) genome_rows[[length(genome_rows) + 1]] <- row
      active_record <- NULL
      sequence_parts <- character()
    } else if (!is.null(active_record) && length(sequence_parts) >= 0 &&
               grepl("^[[:space:]]+[acgtnACGTN]", line)) {
      # Remove the trailing per-line base count and all whitespace.
      bases <- gsub("[^A-Za-z]", "", line)
      sequence_parts <- c(sequence_parts, tolower(bases))
    }
  }
  
  genome_positions <- if (length(genome_rows)) {
    do.call(rbind, genome_rows)
  } else {
    data.frame(chromosome = character(), position = integer())
  }
  
  gff <- if (length(feature_rows)) {
    do.call(rbind, feature_rows)
  } else {
    data.frame(
      chromosome = character(), source = character(), feature_type = character(),
      start = integer(), end = integer(), score = character(),
      feature_strand = character(), feature_phase = character(),
      attributes = character(), feature_name = character(), feature_ID = character()
    )
  }
  
  # Match read.gff(): omit whole-record source/region entries.
  gff <- gff[gff$feature_type != "source", , drop = FALSE]
  
  if (!is.null(chr)) {
    gff <- gff[gff$chromosome == chr, , drop = FALSE]
  }
  if (!is.null(st)) {
    gff <- gff[gff$start >= st, , drop = FALSE]
  }
  if (!is.null(en)) {
    gff <- gff[gff$end <= en, , drop = FALSE]
  }
  
  list(
    genome_positions = genome_positions,
    gff = gff
  )
}
#test_embl <- read.embl(embl_file)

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



