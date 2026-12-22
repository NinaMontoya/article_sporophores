

###ANÁLISIS DE SECUENCIAS DE ESPOROFOROS: PERFILES FUNCIONALES.


#Cargar tabla
table_funciones <- read.delim("/Users/ninamontoya/Desktop/mixomicetos/esporoforos/analisisR/funciones_esporoforos.txt", row.names = 1, check.names = FALSE)

#Cargar taxonomía
taxonomy_funciones <- read.delim("/Users/ninamontoya/Desktop/mixomicetos/esporoforos/analisisR/taxonomy_funciones.tsv", check.names = FALSE) %>%
  column_to_rownames(var="OTUID")

#Comprobar renombre de columna
colnames(taxonomy_funciones)

#Cargar metadata
metadata <- read.delim("/Users/ninamontoya/Desktop/mixomicetos/esporoforos/analisisR/metadata_esporoforos.txt", check.names = FALSE)

#Filtrar y ordenar datos
funciones_order <- metadata$OTUID[metadata$OTUID %in% colnames(table_funciones)]
table_funcion_order <- table_funciones[, funciones_order]
metadata_funcion_order <- metadata[metadata$OTUID %in% funciones_order, ]


#Unir tabla y taxonomia
otu_funciones <- merge_feature_taxonomy(table = table_funcion_order,
                                        taxonomy = taxonomy_funciones)


#FUNCIÓN#
functional_heatmap_plot <- function(
    table,
    metadata = NULL,
    condition1 = NULL,
    top_n = 10,
    cluster = FALSE,
    show_column_names = TRUE,
    colors_condition1 = NULL,
    name_legend_condition1 = NULL,
    max_label_length = 60
) {
  
  # ==================================================
  # 1. Verificar paquetes
  # ==================================================
  
  packages <- c(
    "ComplexHeatmap",
    "grid",
    "viridisLite"
  )
  
  missing_packages <- packages[
    !vapply(
      packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]
  
  if (length(missing_packages) > 0) {
    stop(
      "Instala los siguientes paquetes: ",
      paste(missing_packages, collapse = ", ")
    )
  }
  
  # ==================================================
  # 2. Preparar tabla
  # ==================================================
  
  table <- as.data.frame(
    table,
    check.names = FALSE
  )
  
  tax_col <- which(
    tolower(names(table)) == "taxonomy"
  )
  
  if (length(tax_col) != 1) {
    stop("Debe existir exactamente una columna llamada taxonomy.")
  }
  
  # Extraer nombres de las rutas
  features <- as.character(table[[tax_col]])
  
  # Separar matriz de abundancias
  abundance <- table[, -tax_col, drop = FALSE]
  
  if (anyDuplicated(names(abundance))) {
    stop("Hay nombres de muestras duplicados.")
  }
  
  # Convertir solamente las abundancias
  abundance[] <- lapply(
    abundance,
    function(x) as.numeric(as.character(x))
  )
  
  abundance <- as.matrix(abundance)
  
  if (anyNA(abundance) || any(!is.finite(abundance))) {
    stop("Hay valores NA o no numéricos en las abundancias.")
  }
  
  if (any(abundance < 0)) {
    stop("Las abundancias no pueden ser negativas.")
  }
  
  if (anyDuplicated(features)) {
    stop("Hay nombres de rutas metabólicas duplicados.")
  }
  
  if (anyNA(features) || any(features == "")) {
    stop("Hay nombres de rutas metabólicas vacíos.")
  }
  
  if (nrow(abundance) == 0 || ncol(abundance) == 0) {
    stop("La matriz de abundancias está vacía.")
  }
  
  # ==================================================
  # 3. Calcular abundancia relativa
  # ==================================================
  
  sample_sums <- colSums(abundance)
  
  if (any(sample_sums == 0)) {
    stop("Hay muestras cuya abundancia total es cero.")
  }
  
  relative_abundance <- sweep(
    abundance,
    2,
    sample_sums,
    "/"
  ) * 100
  
  # ==================================================
  # 4. Seleccionar las rutas más abundantes
  # ==================================================
  
  mean_abundance <- rowMeans(relative_abundance)
  
  selected <- order(
    mean_abundance,
    decreasing = TRUE
  )
  
  selected <- head(
    selected,
    min(top_n, nrow(relative_abundance))
  )
  
  heatmap_data <- relative_abundance[
    selected,
    ,
    drop = FALSE
  ]
  
  rownames(heatmap_data) <- features[selected]
  
  # ==================================================
  # 5. Organizar metadatos
  # ==================================================
  
  top_annotation <- NULL
  annotation_legends <- list()
  
  if (!is.null(metadata)) {
    
    metadata <- as.data.frame(metadata)
    
    if (ncol(metadata) == 0) {
      stop("Metadata no contiene columnas.")
    }
    
    sample_id <- colnames(metadata)[1]
    
    metadata[[sample_id]] <- as.character(
      metadata[[sample_id]]
    )
    
    common_samples <- colnames(heatmap_data)[
      colnames(heatmap_data) %in% metadata[[sample_id]]
    ]
    
    if (length(common_samples) == 0) {
      stop("No coinciden las muestras entre table y metadata.")
    }
    
    heatmap_data <- heatmap_data[
      ,
      common_samples,
      drop = FALSE
    ]
    
    metadata <- metadata[
      match(common_samples, metadata[[sample_id]]),
      ,
      drop = FALSE
    ]
    
    rownames(metadata) <- common_samples
    
  } else if (!is.null(condition1)) {
    
    stop("Se necesita metadata para utilizar condition1.")
    
  }
  
  # ==================================================
  # 6. Anotación de grupos experimentales
  # ==================================================
  
  if (!is.null(condition1)) {
    
    if (!condition1 %in% colnames(metadata)) {
      stop("La variable condition1 no existe en metadata.")
    }
    
    groups <- trimws(
      as.character(metadata[[condition1]])
    )
    
    if (anyNA(groups) || any(groups == "")) {
      stop("Hay valores faltantes en la variable de agrupación.")
    }
    
    unique_groups <- sort(unique(groups))
    
    # Colores automáticos
    default_colors <- c(
      "#1B9E77",
      "#D95F02",
      "#7570B3",
      "#E7298A",
      "#66A61E",
      "#E6AB02"
    )
    
    if (is.null(colors_condition1)) {
      
      colors_condition1 <- setNames(
        rep(
          default_colors,
          length.out = length(unique_groups)
        ),
        unique_groups
      )
      
    } else {
      
      if (is.null(names(colors_condition1))) {
        
        if (length(colors_condition1) != length(unique_groups)) {
          stop(
            "El número de colores debe coincidir con el número de grupos."
          )
        }
        
        names(colors_condition1) <- unique_groups
        
      } else {
        
        missing_groups <- setdiff(
          unique_groups,
          names(colors_condition1)
        )
        
        if (length(missing_groups) > 0) {
          stop(
            "Faltan colores para: ",
            paste(missing_groups, collapse = ", ")
          )
        }
      }
    }
    
    colors_condition1 <- colors_condition1[
      unique_groups
    ]
    
    # Anotación superior SIN leyenda automática
    top_annotation <- ComplexHeatmap::HeatmapAnnotation(
      
      df = data.frame(
        Microbiota = factor(
          groups,
          levels = unique_groups
        )
      ),
      
      col = list(
        Microbiota = colors_condition1
      ),
      
      show_legend = FALSE,
      
      show_annotation_name = TRUE,
      
      annotation_name_gp = grid::gpar(
        fontsize = 11,
        fontface = "bold"
      )
    )
    
    # Única leyenda manual para los grupos
    annotation_legends[[1]] <- ComplexHeatmap::Legend(
      
      title = if (is.null(name_legend_condition1)) {
        condition1
      } else {
        name_legend_condition1
      },
      
      at = unique_groups,
      
      legend_gp = grid::gpar(
        fill = colors_condition1
      )
    )
  }
  
  # ==================================================
  # 7. Transformar abundancias en 13 niveles discretos
  # ==================================================
  
  abundance_breaks <- c(
    0.001,
    0.005,
    0.01,
    0.1,
    0.2,
    1,
    2,
    5,
    10,
    25,
    50,
    75
  )
  
  heatmap_matrix <- matrix(
    
    findInterval(
      as.numeric(heatmap_data),
      vec = abundance_breaks,
      left.open = TRUE
    ),
    
    nrow = nrow(heatmap_data),
    
    ncol = ncol(heatmap_data),
    
    dimnames = dimnames(heatmap_data)
  )
  
  # ==================================================
  # 8. Escala discreta de 13 colores
  # ==================================================
  
  palette <- viridisLite::viridis(
    13,
    option = "C",
    direction = -1
  )
  
  names(palette) <- as.character(0:12)
  
  legend_labels <- c(
    "0",
    "0.001–0.005",
    "0.005–0.01",
    "0.01–0.1",
    "0.1–0.2",
    "0.2–1",
    "1–2",
    "2–5",
    "5–10",
    "10–25",
    "25–50",
    "50–75",
    ">75"
  )
  
  stopifnot(
    length(palette) == 13,
    length(legend_labels) == 13,
    identical(names(palette), as.character(0:12))
  )
  
  # ==================================================
  # 9. Acortar etiquetas largas
  # ==================================================
  
  original_labels <- rownames(heatmap_matrix)
  
  shortened_labels <- ifelse(
    
    nchar(original_labels) > max_label_length,
    
    paste0(
      substr(
        original_labels,
        1,
        max_label_length - 3
      ),
      "..."
    ),
    
    original_labels
  )
  
  rownames(heatmap_matrix) <- shortened_labels
  
  # ==================================================
  # 10. Construir heatmap
  # ==================================================
  
  ht <- ComplexHeatmap::Heatmap(
    
    heatmap_matrix,
    
    name = "Relative abundance (%)",
    
    col = palette,
    
    cluster_rows = cluster,
    
    cluster_columns = FALSE,
    
    show_column_names = show_column_names,
    
    show_row_names = TRUE,
    
    row_names_gp = grid::gpar(
      fontsize = 7
    ),
    
    column_names_gp = grid::gpar(
      fontsize = 9
    ),
    
    rect_gp = grid::gpar(
      col = "white",
      lwd = 0.5
    ),
    
    top_annotation = top_annotation,
    
    heatmap_legend_param = list(
      
      at = 0:12,
      
      labels = legend_labels,
      
      title = "Relative abundance (%)",
      
      direction = "horizontal",
      
      nrow = 1,
      
      legend.justification = "center",
      
      legend_width = grid::unit(
        120,
        "mm"
      ),
      
      title_gp = grid::gpar(
        fontsize = 10,
        fontface = "bold"
      ),
      
      labels_gp = grid::gpar(
        fontsize = 8
      )
    )
  )
  
  # ==================================================
  # 11. Dibujar heatmap
  # ==================================================
  
  if (length(annotation_legends) > 0) {
    
    ComplexHeatmap::draw(
      
      ht,
      
      annotation_legend_list = annotation_legends,
      
      heatmap_legend_side = "top",
      
      annotation_legend_side = "right",
      
      merge_legend = FALSE
    )
    
  } else {
    
    ComplexHeatmap::draw(
      ht,
      heatmap_legend_side = "top"
    )
    
  }
  
  invisible(ht)
}

#Correr función y guardar figura
png("heatmap_funcional.png", width = 12, height = 6, res = 300, units = "in")
functional_heatmap_plot(table = otu_funciones,
                        metadata = metadata_funcion_order,
                        top_n = 25,
                        condition1 = "Microbiota",
                        colors_condition1 = c("Eubiosis" = "#1B9E77",
                        "Disbiosis" = "#D95F02", "Antibiotico" = "#7570B3"),
                        name_legend_condition1 = "Microbiota",
                        show_column_names = TRUE,
                        cluster = FALSE
                        )

dev.off()
