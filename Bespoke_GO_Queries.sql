-- Bespoke GO Task SQL Queries
-- Group 2

USE DCDM_database_normalized;

SELECT
    TABLE_NAME,
    COLUMN_NAME,
    DATA_TYPE,
    COLUMN_KEY
FROM information_schema.COLUMNS
WHERE TABLE_SCHEMA = 'DCDM_database_normalized'
AND TABLE_NAME IN (
    'mouse_gene',
    'gene_product',
    'protein_GO',
    'go_term',
    'raw_protein_GO'
)
ORDER BY TABLE_NAME, ORDINAL_POSITION;

-- Query 1: Overview of the bespoke GO dataset
-- Summarise the number of annotations, genes,
-- protein accessions and GO terms.

SELECT
    COUNT(*) AS total_GO_annotations,
    COUNT(DISTINCT DB_object_symbol) AS unique_gene_symbols,
    COUNT(DISTINCT DB_object_id) AS unique_protein_accessions,
    COUNT(DISTINCT GO_id) AS unique_GO_terms
FROM raw_protein_GO;

-- Query 2: Species and taxonomy validation
-- Verify that the GO annotations belong to Mus musculus.

SELECT
    taxon,
    COUNT(*) AS total_annotations,
    COUNT(DISTINCT DB_object_symbol) AS unique_genes,
    COUNT(DISTINCT DB_object_id) AS unique_proteins
FROM raw_protein_GO
GROUP BY taxon
ORDER BY total_annotations DESC;

-- Query 3: Symbol-based gene matching
-- Match gene product symbols to mouse gene symbols.

SELECT
    COUNT(*) AS total_bespoke_genes,

    SUM(CASE WHEN candidate_count > 0
        THEN 1 ELSE 0 END) AS matched_genes,

    SUM(CASE WHEN candidate_count = 0
        THEN 1 ELSE 0 END) AS unmatched_genes,

    SUM(CASE WHEN candidate_count > 1
        THEN 1 ELSE 0 END) AS ambiguous_genes,

    ROUND(
        100.0 * SUM(CASE WHEN candidate_count > 0
            THEN 1 ELSE 0 END)
        / NULLIF(COUNT(*), 0),
        2
    ) AS matching_percentage

FROM (
    SELECT
        gp.DB_object_symbol,
        COUNT(DISTINCT mg.gene_accession_id)
            AS candidate_count

    FROM gene_product AS gp

    LEFT JOIN mouse_gene AS mg
        ON LOWER(TRIM(gp.DB_object_symbol))
         = LOWER(TRIM(mg.gene_symbol))

    WHERE gp.taxon = 'taxon:10090'

    GROUP BY gp.DB_object_symbol
) AS symbol_matching;

-- Query 4: Retrieve protein information for selected genes
-- Replace the gene symbols in the IN clause as required.
-- LEFT JOIN retains proteins without a matched mouse gene ID.

SELECT DISTINCT
    gp.DB_object_symbol AS gene_symbol,
    mg.gene_accession_id AS gene_stable_id,
    gp.DB AS source_database,
    gp.DB_object_id AS protein_accession,
    gp.DB_object_name AS protein_name,
    gp.DB_object_synonym AS synonyms,
    gp.DB_object_type AS object_type,
    gp.taxon,

    CASE
        WHEN mg.gene_accession_id IS NULL
        THEN 'Unmatched'
        ELSE 'Matched'
    END AS matching_status

FROM gene_product AS gp

LEFT JOIN mouse_gene AS mg
    ON LOWER(TRIM(gp.DB_object_symbol))
     = LOWER(TRIM(mg.gene_symbol))

WHERE gp.taxon = 'taxon:10090'
AND gp.DB_object_symbol IN (
    'Slc12a2',
    'Cdc7',
    'Gne',
    'Stxbp4',
    'Kcnv1'
)

ORDER BY gene_symbol, protein_accession;

-- Query 5: Retrieve GO annotations for selected genes
-- Include both matched and unmatched gene products.

SELECT
    gp.DB_object_symbol AS gene_symbol,
    mg.gene_accession_id AS gene_stable_id,
    gp.DB_object_id AS protein_accession,
    gp.DB_object_name AS protein_name,
    pg.GO_id,

    CASE gt.aspect
        WHEN 'P' THEN 'Biological Process'
        WHEN 'F' THEN 'Molecular Function'
        WHEN 'C' THEN 'Cellular Component'
        ELSE 'Unknown'
    END AS GO_category,

    pg.relation,
    pg.evidence_code,
    pg.DB_reference,
    pg.with_from,
    pg.date AS annotation_date,
    pg.assigned_by

FROM gene_product AS gp

LEFT JOIN mouse_gene AS mg
    ON LOWER(TRIM(gp.DB_object_symbol))
     = LOWER(TRIM(mg.gene_symbol))
     
LEFT JOIN protein_GO AS pg
    ON gp.product_id = pg.product_id

LEFT JOIN go_term AS gt
    ON pg.GO_id = gt.GO_id

WHERE gp.taxon = 'taxon:10090'
AND gp.DB_object_symbol IN (
    'Slc12a2',
    'Cdc7',
    'Gne',
    'Stxbp4',
    'Kcnv1'
)

ORDER BY gene_symbol, protein_accession, pg.GO_id;

-- Query 6: Summarise GO annotations by functional category
-- Count annotations, distinct GO terms, proteins and genes.

SELECT
    gt.aspect AS GO_aspect,

    CASE gt.aspect
        WHEN 'P' THEN 'Biological Process'
        WHEN 'F' THEN 'Molecular Function'
        WHEN 'C' THEN 'Cellular Component'
        ELSE 'Unknown'
    END AS GO_category,

    COUNT(pg.id) AS total_annotations,

    COUNT(DISTINCT pg.GO_id) AS unique_GO_terms,

    COUNT(DISTINCT gp.product_id) AS unique_proteins,

    COUNT(DISTINCT gp.DB_object_symbol) AS unique_genes,

    ROUND(
        100.0 * COUNT(pg.id) /
        NULLIF(
            (SELECT COUNT(*) FROM protein_GO), 0
        ),
        2
    ) AS annotation_percentage

FROM protein_GO AS pg

LEFT JOIN gene_product AS gp
    ON pg.product_id = gp.product_id

LEFT JOIN go_term AS gt
    ON pg.GO_id = gt.GO_id

GROUP BY gt.aspect

ORDER BY total_annotations DESC;

-- Query 7A: Identify unmatched bespoke genes
-- using gene symbol matching.

SELECT
    gp.DB_object_symbol AS gene_symbol,
    COUNT(DISTINCT gp.product_id) AS protein_count,
    'No matching gene symbol' AS matching_status

FROM gene_product AS gp

LEFT JOIN mouse_gene AS mg
    ON LOWER(TRIM(gp.DB_object_symbol))
     = LOWER(TRIM(mg.gene_symbol))

WHERE gp.taxon = 'taxon:10090'
AND mg.gene_accession_id IS NULL

GROUP BY gp.DB_object_symbol

ORDER BY gene_symbol;

-- Query 7B: Count unmatched bespoke gene symbols.

SELECT
    COUNT(DISTINCT gp.DB_object_symbol)
        AS unmatched_gene_count,

    COUNT(DISTINCT gp.product_id)
        AS unmatched_protein_count

FROM gene_product AS gp

LEFT JOIN mouse_gene AS mg
    ON LOWER(TRIM(gp.DB_object_symbol))
     = LOWER(TRIM(mg.gene_symbol))

WHERE gp.taxon = 'taxon:10090'
AND mg.gene_accession_id IS NULL;

-- Inspect table structures for phenotype
-- and disease association queries.

SELECT
    TABLE_NAME,
    COLUMN_NAME,
    DATA_TYPE,
    COLUMN_KEY
FROM information_schema.COLUMNS
WHERE TABLE_SCHEMA = 'DCDM_database_normalized'
AND TABLE_NAME IN (
    'analysis_data',
    'mouse_allele',
    'mouse_genotype',
    'disease_association',
    'disease',
    'human_gene'
)
ORDER BY TABLE_NAME, ORDINAL_POSITION;

-- Query 8A: Check phenotype and disease coverage
-- for selected bespoke genes.
-- Aggregate each dataset separately to avoid inflated counts.

SELECT
    bg.gene_symbol,
    mg.gene_accession_id AS gene_stable_id,

    COALESCE(ph.phenotype_count, 0)
        AS phenotype_records,

    COALESCE(ph.significant_count, 0)
        AS significant_records,

    COALESCE(ds.disease_count, 0)
        AS associated_diseases,

    COALESCE(ds.human_gene_count, 0)
        AS associated_human_genes,

    CASE
        WHEN mg.gene_accession_id IS NULL
        THEN 'No matching mouse gene'
        WHEN ph.phenotype_count IS NULL
        THEN 'No phenotype records'
        ELSE 'Phenotype data available'
    END AS phenotype_status

FROM (
    SELECT DISTINCT
        DB_object_symbol AS gene_symbol
    FROM gene_product
    WHERE taxon = 'taxon:10090'
    AND DB_object_symbol IN (
        'Slc12a2',
        'Cdc7',
        'Gne',
        'Stxbp4',
        'Kcnv1'
    )
) AS bg

LEFT JOIN mouse_gene AS mg
    ON LOWER(TRIM(bg.gene_symbol))
     = LOWER(TRIM(mg.gene_symbol))

LEFT JOIN (
    SELECT
        gene_accession_id,
        COUNT(*) AS phenotype_count,
        SUM(CASE
            WHEN pvalue >= 0 AND pvalue < 0.05
            THEN 1 ELSE 0
        END) AS significant_count
    FROM analysis_data
    GROUP BY gene_accession_id
) AS ph
    ON mg.gene_accession_id = ph.gene_accession_id

LEFT JOIN (
    SELECT
        gene_accession_id,
        COUNT(DISTINCT do_id) AS disease_count,
        COUNT(DISTINCT hgnc_id) AS human_gene_count
    FROM disease_association
    GROUP BY gene_accession_id
) AS ds
    ON mg.gene_accession_id = ds.gene_accession_id

ORDER BY bg.gene_symbol;

-- Query 8B: Retrieve detailed human disease associations
-- for selected bespoke genes.

SELECT DISTINCT
    gp.DB_object_symbol AS mouse_gene_symbol,
    mg.gene_accession_id AS mouse_gene_stable_id,
    hg.hgnc_id,
    hg.gene_symbol AS human_gene_symbol,
    hg.gene_name AS human_gene_name,
    d.do_id AS disease_ontology_id,
    d.disease_name

FROM gene_product AS gp

INNER JOIN mouse_gene AS mg
    ON LOWER(TRIM(gp.DB_object_symbol))
     = LOWER(TRIM(mg.gene_symbol))

INNER JOIN disease_association AS da
    ON mg.gene_accession_id = da.gene_accession_id

LEFT JOIN human_gene AS hg
    ON da.hgnc_id = hg.hgnc_id

LEFT JOIN disease AS d
    ON da.do_id = d.do_id

WHERE gp.taxon = 'taxon:10090'
AND gp.DB_object_symbol IN (
    'Slc12a2',
    'Cdc7',
    'Gne',
    'Stxbp4',
    'Kcnv1'
)

ORDER BY mouse_gene_symbol, disease_name;

-- Query 9A: Validate GO data completeness
-- and relational integrity.

SELECT
    'Raw GO annotations' AS validation_item,
    COUNT(*) AS record_count
FROM raw_protein_GO

UNION ALL

SELECT
    'Normalised GO annotations',
    COUNT(*)
FROM protein_GO

UNION ALL

SELECT
    'Gene products',
    COUNT(*)
FROM gene_product

UNION ALL

SELECT
    'GO terms',
    COUNT(*)
FROM go_term

UNION ALL

SELECT
    'Annotations without matching protein',
    COUNT(*)
FROM protein_GO AS pg
LEFT JOIN gene_product AS gp
    ON pg.product_id = gp.product_id
WHERE gp.product_id IS NULL

UNION ALL

SELECT
    'Annotations without matching GO term',
    COUNT(*)
FROM protein_GO AS pg
LEFT JOIN go_term AS gt
    ON pg.GO_id = gt.GO_id
WHERE gt.GO_id IS NULL;

-- Query 9B: Validate GO annotation evidence codes.

SELECT
    evidence_code,
    COUNT(*) AS annotation_count,
    ROUND(
        100.0 * COUNT(*) /
        NULLIF(
            (SELECT COUNT(*) FROM protein_GO), 0
        ),
        2
    ) AS percentage
FROM protein_GO
GROUP BY evidence_code
ORDER BY annotation_count DESC;