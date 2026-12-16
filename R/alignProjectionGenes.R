alignProjectionGenes <- function(proj_dataset, list_component){

    proj_dataset = as.matrix(proj_dataset)

    if(length(list_component) == 0L){
        stop("No component matrices supplied.", call. = FALSE)
    }

    component_gene_names = rownames(list_component[[1]])
    projection_gene_names = rownames(proj_dataset)

    # Match genes by name when names are available.

    if(!is.null(component_gene_names) &&
       !is.null(projection_gene_names)){

        if(anyDuplicated(projection_gene_names)){
            stop(
                "Duplicated gene names in projection dataset.",
                call. = FALSE
            )
        }

        common_gene_names = component_gene_names[
            component_gene_names %in% projection_gene_names
        ]

        if(length(common_gene_names) == 0L){
            stop(
                "No genes in common between projection dataset and components.",
                call. = FALSE
            )
        }

        proj_rows = match(
            common_gene_names,
            projection_gene_names
        )

        proj_dataset = proj_dataset[
            proj_rows, , drop = FALSE
        ]

        for(i in seq_along(list_component)){

            gene_names = rownames(list_component[[i]])

            if(is.null(gene_names) ||
               anyDuplicated(gene_names) ||
               !setequal(gene_names, component_gene_names)){

                stop(
                    "Inconsistent or duplicated component gene names.",
                    call. = FALSE
                )
            }

            component_rows = match(
                common_gene_names,
                gene_names
            )

            list_component[[i]] = list_component[[i]][
                component_rows, , drop = FALSE
            ]
        }

        message(
            "Input ", length(projection_gene_names),
            " genes in projection dataset; found ",
            length(common_gene_names),
            " genes in common with ",
            length(component_gene_names),
            " component genes."
        )

    }else{

        # Positional matching when gene names are unavailable.

        expected_rows = nrow(proj_dataset)

        if(any(vapply(
            list_component,
            nrow,
            integer(1)
        ) != expected_rows)){

            stop(
                "Projection dataset and components have different numbers of rows. Supply matching gene names.",
                call. = FALSE
            )
        }

        warning(
            "Gene names unavailable. Assuming identical gene order.",
            call. = FALSE
        )
    }

    return(list(
        dataset = proj_dataset,
        component = list_component
    ))
}
