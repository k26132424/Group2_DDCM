-- Group 2 - Collaborator Genotype Queries
-- IMPC phenotype database

USE DCDM_database_normalized;

-- Check database structure before writing queries.

SELECT
    TABLE_NAME,
    COLUMN_NAME,
    DATA_TYPE,
    COLUMN_KEY
FROM information_schema.COLUMNS
WHERE TABLE_SCHEMA = DATABASE()
AND TABLE_NAME IN (
    'mouse_gene',
    'mouse_allele',
    'mouse_genotype',
    'mouse_strain',
    'analysis_data',
    'life_stage',
    'impc_parameter',
    'impc_procedure',
    'parameter_groups',
    'parameter_group_mapping',
    'procedure_parameter_mapping'
)
ORDER BY TABLE_NAME, ORDINAL_POSITION;

-- Query 1: Retrieve the five candidate mouse genes.
-- Identify their stable IDs and gene symbols.

SELECT
    gene_accession_id,
    gene_symbol
FROM mouse_gene
WHERE LOWER(TRIM(gene_symbol)) IN (
    'nat8f5',
    'tango6',
    'htr1d',
    '4931406c07rik',
    'ppp3ca'
)
ORDER BY gene_symbol;

-- Query 2: Retrieve allele and strain information.

SELECT DISTINCT
    mg.gene_accession_id,
    mg.gene_symbol,
    ma.allele_id,
    ma.allele_symbol,
    ms.strain_id,
    ms.strain_name
FROM mouse_gene AS mg
LEFT JOIN analysis_data AS ad
    ON mg.gene_accession_id = ad.gene_accession_id
LEFT JOIN mouse_allele AS ma
    ON ad.allele_id = ma.allele_id
LEFT JOIN mouse_strain AS ms
    ON ad.strain_id = ms.strain_id
WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)
ORDER BY
    mg.gene_symbol,
    ma.allele_symbol,
    ms.strain_name;

-- Query 3: Retrieve all phenotype measurements
-- and statistical results for the five candidate genes.

SELECT
    mg.gene_accession_id,
    mg.gene_symbol,
    ad.id AS record_id,
    ad.analysis_id,
    ma.allele_symbol,
    ms.strain_name,
    ls.stage_name AS life_stage,
    ad.parameter_id,
    ip.parameter_name,
    ad.pvalue,
    CASE
        WHEN ad.pvalue IS NULL THEN 'Missing'
        WHEN ad.pvalue < 0 OR ad.pvalue > 1 THEN 'Invalid'
        WHEN ad.pvalue < 0.05 THEN 'Significant'
        ELSE 'Not significant'
    END AS significance_status

FROM analysis_data AS ad

JOIN mouse_gene AS mg
    ON ad.gene_accession_id = mg.gene_accession_id

LEFT JOIN mouse_allele AS ma
    ON ad.allele_id = ma.allele_id

LEFT JOIN mouse_strain AS ms
    ON ad.strain_id = ms.strain_id

LEFT JOIN life_stage AS ls
    ON ad.life_stage_id = ls.life_stage_id

LEFT JOIN impc_parameter AS ip
    ON ad.parameter_id = ip.parameter_id

WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)

ORDER BY
    mg.gene_symbol,
    ad.pvalue IS NULL,
    ad.pvalue;

-- Query 4: Retrieve phenotype parameter groups
-- for the five candidate mouse genes.

SELECT
    mg.gene_accession_id,
    mg.gene_symbol,
    ad.id AS record_id,
    ad.analysis_id,
    ad.parameter_id,
    ip.parameter_name,
    COALESCE(pg.group_name, 'Unclassified')
        AS parameter_group,
    ad.pvalue,
    CASE
        WHEN ad.pvalue IS NULL THEN 'Missing'
        WHEN ad.pvalue < 0 OR ad.pvalue > 1 THEN 'Invalid'
        WHEN ad.pvalue < 0.05 THEN 'Significant'
        ELSE 'Not significant'
    END AS significance_status

FROM analysis_data AS ad

JOIN mouse_gene AS mg
    ON ad.gene_accession_id = mg.gene_accession_id

LEFT JOIN impc_parameter AS ip
    ON ad.parameter_id = ip.parameter_id

LEFT JOIN parameter_group_mapping AS pgm
    ON ad.parameter_id = pgm.parameter_id

LEFT JOIN parameter_groups AS pg
    ON pgm.group_id = pg.group_id

WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)

ORDER BY
    mg.gene_symbol,
    parameter_group,
    ad.pvalue;

-- Query 5: Retrieve experimental procedures
-- associated with phenotype parameters
-- for the five candidate mouse genes.

SELECT
    mg.gene_accession_id,
    mg.gene_symbol,
    ad.id AS record_id,
    ad.analysis_id,
    ad.parameter_id,
    ip.parameter_name,
    pr.id AS procedure_id,
    pr.parameter_origin_ID,
    pr.name AS procedure_name,
    pr.description AS procedure_description,
    pr.mandatory,
    ad.pvalue,
    CASE
        WHEN ad.pvalue IS NULL THEN 'Missing'
        WHEN ad.pvalue < 0 OR ad.pvalue > 1 THEN 'Invalid'
        WHEN ad.pvalue < 0.05 THEN 'Significant'
        ELSE 'Not significant'
    END AS significance_status

FROM analysis_data AS ad

JOIN mouse_gene AS mg
    ON ad.gene_accession_id = mg.gene_accession_id

LEFT JOIN impc_parameter AS ip
    ON ad.parameter_id = ip.parameter_id

LEFT JOIN procedure_parameter_mapping AS ppm
    ON ad.parameter_id = ppm.parameter_id

LEFT JOIN impc_procedure AS pr
    ON ppm.procedure_id = pr.id

WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)

ORDER BY
    mg.gene_symbol,
    pr.name,
    ad.pvalue;

-- Query 6: Retrieve nominally significant phenotypes
-- for the five candidate mouse genes.
-- Significance threshold: unadjusted p-value < 0.05.
-- Aggregate group and procedure names to avoid
-- counting the same analysis record multiple times.

SELECT
    mg.gene_accession_id,
    mg.gene_symbol,
    ad.id AS record_id,
    ad.analysis_id,
    ma.allele_symbol,
    ms.strain_name,
    ls.stage_name AS life_stage,
    ad.parameter_id,
    ip.parameter_name,

    COALESCE(
        GROUP_CONCAT(
            DISTINCT pg.group_name
            ORDER BY pg.group_name
            SEPARATOR '; '
        ),
        'Unclassified'
    ) AS parameter_groups,

    COALESCE(
        GROUP_CONCAT(
            DISTINCT pr.name
            ORDER BY pr.name
            SEPARATOR '; '
        ),
        'Unmapped'
    ) AS experimental_procedures,

    ad.pvalue

FROM analysis_data AS ad

JOIN mouse_gene AS mg
    ON ad.gene_accession_id = mg.gene_accession_id

LEFT JOIN mouse_allele AS ma
    ON ad.allele_id = ma.allele_id

LEFT JOIN mouse_strain AS ms
    ON ad.strain_id = ms.strain_id

LEFT JOIN life_stage AS ls
    ON ad.life_stage_id = ls.life_stage_id

LEFT JOIN impc_parameter AS ip
    ON ad.parameter_id = ip.parameter_id

LEFT JOIN parameter_group_mapping AS pgm
    ON ad.parameter_id = pgm.parameter_id

LEFT JOIN parameter_groups AS pg
    ON pgm.group_id = pg.group_id

LEFT JOIN procedure_parameter_mapping AS ppm
    ON ad.parameter_id = ppm.parameter_id

LEFT JOIN impc_procedure AS pr
    ON ppm.procedure_id = pr.id

WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)
AND ad.pvalue >= 0
AND ad.pvalue < 0.05

GROUP BY
    mg.gene_accession_id,
    mg.gene_symbol,
    ad.id,
    ad.analysis_id,
    ma.allele_symbol,
    ms.strain_name,
    ls.stage_name,
    ad.parameter_id,
    ip.parameter_name,
    ad.pvalue

ORDER BY
    mg.gene_symbol,
    ad.pvalue;

-- Query 7: Retrieve human disease associations
-- and associated mouse genotype identifiers
-- for the five candidate mouse genes.

SELECT DISTINCT
    mg.gene_accession_id,
    mg.gene_symbol,
    hg.hgnc_id,
    hg.gene_symbol AS human_gene_symbol,
    hg.gene_name AS human_gene_name,
    d.do_id AS disease_id,
    d.disease_name,
    mgt.mouse_genotype_id,

    CASE
        WHEN d.do_id IS NULL
            THEN 'No disease association found'
        ELSE 'Disease association found'
    END AS disease_status

FROM mouse_gene AS mg

LEFT JOIN disease_association AS da
    ON mg.gene_accession_id = da.gene_accession_id

LEFT JOIN human_gene AS hg
    ON da.hgnc_id = hg.hgnc_id

LEFT JOIN disease AS d
    ON da.do_id = d.do_id

LEFT JOIN mouse_genotype AS mgt
    ON da.genotype_key = mgt.genotype_key

WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)

ORDER BY
    mg.gene_symbol,
    d.disease_name,
    mgt.mouse_genotype_id;

-- Query 8: Retrieve protein products and GO annotations
-- associated with the five candidate mouse genes.
-- Match mouse gene symbols to gene product symbols.

SELECT DISTINCT
    mg.gene_accession_id,
    mg.gene_symbol,
    gp.DB AS source_database,
    gp.DB_object_id AS protein_accession,
    gp.DB_object_symbol AS protein_gene_symbol,
    gp.DB_object_name AS protein_name,
    gp.DB_object_type AS product_type,
    gp.taxon,
    gt.GO_id,

    CASE gt.aspect
        WHEN 'P' THEN 'Biological Process'
        WHEN 'F' THEN 'Molecular Function'
        WHEN 'C' THEN 'Cellular Component'
        ELSE NULL
    END AS GO_aspect,

    pgo.relation,
    pgo.evidence_code,
    pgo.DB_reference,
    pgo.assigned_by,

    CASE
        WHEN gp.product_id IS NULL
            THEN 'No protein match found'
        WHEN pgo.GO_id IS NULL
            THEN 'Protein found without GO annotation'
        ELSE 'GO annotation found'
    END AS annotation_status

FROM mouse_gene AS mg

LEFT JOIN gene_product AS gp
    ON LOWER(TRIM(mg.gene_symbol)) =
       LOWER(TRIM(gp.DB_object_symbol))
    AND gp.taxon = 'taxon:10090'

LEFT JOIN protein_GO AS pgo
    ON gp.product_id = pgo.product_id

LEFT JOIN go_term AS gt
    ON pgo.GO_id = gt.GO_id

WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)

ORDER BY
    mg.gene_symbol,
    protein_accession,
    gt.GO_id;

-- Validation: Check target gene symbols
-- directly against the raw GO annotation data.

SELECT
    DB_object_symbol,
    COUNT(*) AS annotation_count,
    COUNT(DISTINCT DB_object_id) AS protein_count,
    COUNT(DISTINCT GO_id) AS GO_term_count

FROM raw_protein_GO

WHERE LOWER(TRIM(DB_object_symbol)) IN (
    '4931406c07rik',
    'htr1d',
    'nat8f5',
    'tango6',
    'ppp3ca'
)

GROUP BY DB_object_symbol;

-- Query 9: Summarise phenotype, disease, protein
-- and GO annotation information for the target genes.
-- Aggregate each data source independently to
-- prevent inflated counts caused by multiple joins.

WITH phenotype_summary AS (
    SELECT
        gene_accession_id,
        COUNT(*) AS total_phenotype_records,
        COUNT(DISTINCT parameter_id) AS unique_parameters,

        SUM(CASE
            WHEN pvalue >= 0 AND pvalue < 0.05
            THEN 1 ELSE 0
        END) AS significant_records,

        SUM(CASE
            WHEN pvalue >= 0.05 AND pvalue <= 1
            THEN 1 ELSE 0
        END) AS non_significant_records,

        SUM(CASE
            WHEN pvalue IS NULL
            THEN 1 ELSE 0
        END) AS missing_pvalues,

        SUM(CASE
            WHEN pvalue < 0 OR pvalue > 1
            THEN 1 ELSE 0
        END) AS invalid_pvalues

    FROM analysis_data
    GROUP BY gene_accession_id
),

disease_summary AS (
    SELECT
        gene_accession_id,
        COUNT(DISTINCT do_id) AS disease_count,
        COUNT(DISTINCT hgnc_id) AS human_gene_count,
        COUNT(DISTINCT genotype_key) AS genotype_count

    FROM disease_association
    GROUP BY gene_accession_id
),

go_summary AS (
    SELECT
        mg.gene_accession_id,
        COUNT(DISTINCT gp.product_id) AS protein_count,
        COUNT(DISTINCT pgo.GO_id) AS GO_term_count,
        COUNT(DISTINCT pgo.id) AS GO_annotation_count

    FROM mouse_gene AS mg

    LEFT JOIN gene_product AS gp
        ON LOWER(TRIM(mg.gene_symbol)) =
           LOWER(TRIM(gp.DB_object_symbol))
        AND gp.taxon = 'taxon:10090'

    LEFT JOIN protein_GO AS pgo
        ON gp.product_id = pgo.product_id

    WHERE mg.gene_accession_id IN (
        'MGI:1918234',
        'MGI:96276',
        'MGI:1916299',
        'MGI:2142786',
         'MGI:107164'
    )

    GROUP BY mg.gene_accession_id
)

SELECT
    mg.gene_accession_id,
    mg.gene_symbol,

    COALESCE(ps.total_phenotype_records, 0)
        AS total_phenotype_records,

    COALESCE(ps.unique_parameters, 0)
        AS unique_parameters,

    COALESCE(ps.significant_records, 0)
        AS significant_records,

    COALESCE(ps.non_significant_records, 0)
        AS non_significant_records,

    COALESCE(ps.missing_pvalues, 0)
        AS missing_pvalues,

    COALESCE(ps.invalid_pvalues, 0)
        AS invalid_pvalues,

    ROUND(
        100.0 * ps.significant_records /
        NULLIF(ps.significant_records +
               ps.non_significant_records, 0),
        2
    ) AS significant_percentage,

    COALESCE(ds.disease_count, 0)
        AS disease_count,

    COALESCE(ds.human_gene_count, 0)
        AS human_gene_count,

    COALESCE(ds.genotype_count, 0)
        AS disease_linked_genotype_count,

    COALESCE(gs.protein_count, 0)
        AS protein_count,

    COALESCE(gs.GO_term_count, 0)
        AS GO_term_count,

    COALESCE(gs.GO_annotation_count, 0)
        AS GO_annotation_count

FROM mouse_gene AS mg

LEFT JOIN phenotype_summary AS ps
    ON mg.gene_accession_id = ps.gene_accession_id

LEFT JOIN disease_summary AS ds
    ON mg.gene_accession_id = ds.gene_accession_id

LEFT JOIN go_summary AS gs
    ON mg.gene_accession_id = gs.gene_accession_id

WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)

ORDER BY mg.gene_symbol;

-- Query 10: Assess experimental procedure mapping coverage
-- for the five candidate mouse genes.
-- Count distinct phenotype records to avoid inflated counts
-- caused by one-to-many procedure relationships.

SELECT
    mg.gene_accession_id,
    mg.gene_symbol,

    COUNT(DISTINCT ad.id) AS total_records,

    COUNT(DISTINCT CASE
        WHEN pr.id IS NOT NULL
        THEN ad.id
    END) AS matched_procedure,

    COUNT(DISTINCT ad.id) -
    COUNT(DISTINCT CASE
        WHEN pr.id IS NOT NULL
        THEN ad.id
    END) AS unmatched_procedure,

    ROUND(
        100.0 * COUNT(DISTINCT CASE
            WHEN pr.id IS NOT NULL
            THEN ad.id
        END) /
        NULLIF(COUNT(DISTINCT ad.id), 0),
        2
    ) AS coverage_percent

FROM mouse_gene AS mg

JOIN analysis_data AS ad
    ON mg.gene_accession_id = ad.gene_accession_id

LEFT JOIN procedure_parameter_mapping AS ppm
    ON ad.parameter_id = ppm.parameter_id

LEFT JOIN impc_procedure AS pr
    ON ppm.procedure_id = pr.id

WHERE mg.gene_accession_id IN (
    'MGI:1918234',
    'MGI:96276',
    'MGI:1916299',
    'MGI:2142786',
    'MGI:107164'
)

GROUP BY
    mg.gene_accession_id,
    mg.gene_symbol

ORDER BY mg.gene_symbol;

-- Validation: Assess the coverage of parameter identifiers
-- across different phenotyping data sources.

SELECT
    SUBSTRING_INDEX(parameter_id, '_', 1) AS id_prefix,
    COUNT(DISTINCT parameter_id) AS parameter_count,
    COUNT(*) AS mapping_count

FROM procedure_parameter_mapping

GROUP BY SUBSTRING_INDEX(parameter_id, '_', 1)

ORDER BY parameter_count DESC;