CREATE DATABASE DCDM_database_normalized ;

USE DCDM_database_normalized;

-- create raw data tables for easy importing

CREATE TABLE IF NOT EXISTS `raw_analysis_data` (
	`gene_accession_id` VARCHAR(50),
	`gene_symbol` VARCHAR(50),
	`allele_symbol` VARCHAR(50),
	`strain_name` VARCHAR(50),
	`parameter_id` VARCHAR(50),
	`pvalue` DOUBLE DEFAULT NULL,
	`parameter_name` VARCHAR(200),
	`life_stage` ENUM('E9.5','E12.5','E15.5','E18.5','Early adult','Late adult','Middle aged adult'),
	`lacz_blood` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_brain` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_colon` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_eye` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_heart` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_kidney` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_liver` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_lung` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_skeletal_muscle` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_skin` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`lacz_vascular_system` ENUM('No data','ambiguous','expression','imageOnly','no expression',
	'tissue not available'),
	`analysis_id` VARCHAR(12),
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	PRIMARY KEY(`id`)
);

CREATE TABLE IF NOT EXISTS `raw_impc_procedure` (
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	`name` VARCHAR(255),
	`description` TEXT,
	`mandatory` VARCHAR(10),
	`parameter_origin_ID` INTEGER,
	PRIMARY KEY(`id`)
);

CREATE TABLE IF NOT EXISTS `raw_impc_parameter_description` (
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	`parameter_origin_ID` INTEGER,
	`name` VARCHAR(255),
	`description` TEXT,
	`parameter_ID` VARCHAR(255),
	PRIMARY KEY(`id`)
);

CREATE TABLE IF NOT EXISTS `raw_disease_info` (
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	`human_gene_symbol` VARCHAR(255),
	`human_gene_name` VARCHAR(255),
	`hgnc_ID_human` VARCHAR(255),
	`DO_name_human` VARCHAR(255),
	`DO_id_human` VARCHAR(255),
	`mouse_genotype_ID` TEXT,
	`mouse_gene_symbol` VARCHAR(255),
	`mgi_mouse_gene_ID` VARCHAR(255),
	PRIMARY KEY(`id`)
);

CREATE TABLE IF NOT EXISTS `raw_protein_GO` (
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	`DB` VARCHAR(255),
	`DB_object_id` VARCHAR(255),
	`DB_object_symbol` VARCHAR(255),
	`relation` VARCHAR(255),
	`GO_id` VARCHAR(255),
	`DB_reference` VARCHAR(255),
	`evidence_code` VARCHAR(255),
	`with_from` VARCHAR(255),
	`aspect` VARCHAR(255),
	`DB_object_name` VARCHAR(255),
	`DB_object_synonym` VARCHAR(255),
	`DB_object_type` VARCHAR(255),
	`taxon` VARCHAR(255),
	`date` VARCHAR(255),
	`assigned_by` VARCHAR(255),
	PRIMARY KEY(`id`)
);


-- mouse_gene: stores mouse gene symbols

CREATE TABLE mouse_gene (
    gene_accession_id VARCHAR(255) PRIMARY KEY,
    gene_symbol VARCHAR(255) NOT NULL,
    INDEX idx_gene_symbol (gene_symbol)
);

-- insert gene symbols from both tables as some genes are NOT in both, UNION deduplicates

INSERT INTO mouse_gene (
    gene_accession_id,
    gene_symbol
)
SELECT DISTINCT
    TRIM(gene_accession_id),
    TRIM(gene_symbol)
FROM raw_analysis_data
WHERE NULLIF(TRIM(gene_accession_id), '') IS NOT NULL
  AND NULLIF(TRIM(gene_symbol), '') IS NOT NULL
UNION
SELECT DISTINCT
    TRIM(mgi_mouse_gene_ID),
    TRIM(mouse_gene_symbol)
FROM raw_disease_info as d
WHERE NULLIF(TRIM(mgi_mouse_gene_ID), '') IS NOT NULL
  AND NULLIF(TRIM(mouse_gene_symbol), '') IS NOT NULL
  AND NOT EXISTS (
    SELECT 1
    FROM raw_analysis_data AS a
    WHERE TRIM(a.gene_accession_id) = TRIM(d.mgi_mouse_gene_ID)
    AND NULLIF(TRIM(a.gene_symbol), '') IS NOT NULL
);

-- mouse_allele: stores mouse allele and related gene

CREATE TABLE mouse_allele (
	`allele_id` INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
	gene_accession_id VARCHAR(255) NOT NULL,
    allele_symbol VARCHAR(255) NOT NULL,
    UNIQUE (gene_accession_id, allele_symbol),
    FOREIGN KEY (gene_accession_id)
    REFERENCES mouse_gene (gene_accession_id)
);


-- insert allele symbols present in raw analysis data

INSERT INTO mouse_allele (
    gene_accession_id,
    allele_symbol
)
SELECT DISTINCT
    g.gene_accession_id,
    TRIM(a.allele_symbol)
FROM raw_analysis_data AS a
JOIN mouse_gene AS g
    ON TRIM(a.gene_accession_id) = g.gene_accession_id
WHERE NULLIF(TRIM(a.allele_symbol), '') IS NOT NULL;

-- mouse_strain: stores mouse strains

CREATE TABLE mouse_strain (
    strain_id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    strain_name VARCHAR(255) NOT NULL UNIQUE
);

-- insert mouse strains present in raw analysis data

INSERT INTO mouse_strain (strain_name)
SELECT DISTINCT TRIM(strain_name)
FROM raw_analysis_data
WHERE NULLIF(TRIM(strain_name), '') IS NOT NULL;


-- life_stage: stores possible values for mouse life stages

CREATE TABLE life_stage (
    life_stage_id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    stage_name VARCHAR(50) NOT NULL UNIQUE
);

-- insert acceptable mouse life stage values according to the SOP

INSERT INTO life_stage (stage_name)
VALUES
    ('E9.5'),
    ('E12.5'),
    ('E15.5'),
    ('E18.5'),
    ('Early adult'),
    ('Late adult'),
    ('Middle aged adult');

-- impc_procedure: stores info on procedures to measure parameters

CREATE TABLE impc_procedure (
    id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    parameter_origin_ID INT NOT NULL UNIQUE,
    name VARCHAR(255),
    description TEXT,
    mandatory VARCHAR(10)
);

-- insert procedure info, REGEXP makes sure only numerical values are accepted as per SOP

INSERT INTO impc_procedure (
    parameter_origin_ID,
    name,
    description,
    mandatory
)
SELECT DISTINCT
    CAST(parameter_origin_ID AS SIGNED),
    TRIM(name),
    TRIM(description),
    TRIM(mandatory)
FROM raw_impc_procedure
WHERE parameter_origin_ID REGEXP '^[0-9]+$';


-- impc_parameter: stores info on parameters including name and description

CREATE TABLE IF NOT EXISTS impc_parameter (
    parameter_id VARCHAR(255) PRIMARY KEY,
    parameter_name VARCHAR(255),
    description TEXT
);

-- insert parameter info from the raw impc parameter descriptions

INSERT INTO impc_parameter (
    parameter_id,
    parameter_name,
    description
)
SELECT
    TRIM(parameter_ID),
    MAX(NULLIF(TRIM(name), '')),
    MAX(NULLIF(TRIM(description), ''))
FROM raw_impc_parameter_description
WHERE NULLIF(TRIM(parameter_ID), '') IS NOT NULL
GROUP BY TRIM(parameter_ID);

/* there are parameters in raw analysis data, that dont have 
entries in the raw impc parameter descriptions. insert those as well */

INSERT INTO impc_parameter (
    parameter_id,
    parameter_name
)
SELECT
    TRIM(a.parameter_id),
    MAX(NULLIF(TRIM(a.parameter_name), ''))
FROM raw_analysis_data AS a
WHERE NULLIF(TRIM(a.parameter_id), '') IS NOT NULL
AND NOT EXISTS (
    SELECT 1
    FROM impc_parameter AS p
    WHERE p.parameter_id = TRIM(a.parameter_id)
)
GROUP BY TRIM(a.parameter_id);



-- procedure_parameter_mapping: map parameters and related procedures for normalization

CREATE TABLE IF NOT EXISTS procedure_parameter_mapping (
    procedure_id INT UNSIGNED NOT NULL,
    parameter_id VARCHAR(255) NOT NULL,

    PRIMARY KEY (procedure_id, parameter_id),

    FOREIGN KEY (procedure_id)
        REFERENCES impc_procedure(id),

    FOREIGN KEY (parameter_id)
        REFERENCES impc_parameter(parameter_id)
);

/* insert parameters and related procedures,
 * make sure parameter_origin_ID is numerical with REGXP,
 * make sure parameter_origin_ID matches in all tables and is integer with CAST
 */

INSERT INTO procedure_parameter_mapping (
    procedure_id,
    parameter_id
)
SELECT DISTINCT
    pr.id,
    pa.parameter_id
    FROM raw_impc_parameter_description AS d
JOIN impc_procedure AS pr
    ON CAST(d.parameter_origin_ID AS SIGNED)
        = pr.parameter_origin_ID
JOIN impc_parameter AS pa
    ON TRIM(d.parameter_ID) = pa.parameter_id
WHERE d.parameter_origin_ID REGEXP '^[0-9]+$';


/* analysis_data: combines analysis data including gene, allele, mouse strain, tested parameter,
mouse life stage, and stores the resulting p value */

CREATE TABLE IF NOT EXISTS analysis_data (
    id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    analysis_id VARCHAR(12),
    gene_accession_id VARCHAR(255),
    allele_id INT UNSIGNED,
    strain_id INT UNSIGNED,
    parameter_id VARCHAR(255),
    life_stage_id INT UNSIGNED,
    pvalue DOUBLE DEFAULT NULL,

    FOREIGN KEY (gene_accession_id)
        REFERENCES mouse_gene(gene_accession_id),

    FOREIGN KEY (allele_id)
        REFERENCES mouse_allele(allele_id),

    FOREIGN KEY (strain_id)
        REFERENCES mouse_strain(strain_id),

    FOREIGN KEY (parameter_id)
        REFERENCES impc_parameter(parameter_id),

    FOREIGN KEY (life_stage_id)
        REFERENCES life_stage(life_stage_id),

    CHECK (pvalue BETWEEN 0 AND 1)
);

-- insert the required ids for associating related data

INSERT INTO analysis_data (
    id,
    analysis_id,
    gene_accession_id,
    allele_id,
    strain_id,
    parameter_id,
    life_stage_id,
    pvalue
)
SELECT
    a.id,
    a.analysis_id,
    g.gene_accession_id,
    ma.allele_id,
    ms.strain_id,
    p.parameter_id,
    ls.life_stage_id,
    a.pvalue
FROM raw_analysis_data AS a
LEFT JOIN mouse_gene AS g
    ON TRIM(a.gene_accession_id) = g.gene_accession_id
LEFT JOIN mouse_allele AS ma
    ON TRIM(a.allele_symbol) = ma.allele_symbol
    AND g.gene_accession_id = ma.gene_accession_id
LEFT JOIN mouse_strain AS ms
    ON TRIM(a.strain_name) = ms.strain_name
LEFT JOIN impc_parameter AS p
    ON TRIM(a.parameter_id) = p.parameter_id
LEFT JOIN life_stage AS ls
    ON TRIM(a.life_stage) = ls.stage_name;


-- tissue: stores possible lacZ tissues, for normalization

CREATE TABLE IF NOT EXISTS tissue (
    tissue_id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    tissue_name VARCHAR(100) NOT NULL UNIQUE
);

-- insert possible tissues tested for lacZ expression

INSERT INTO tissue (tissue_name)
VALUES
    ('Blood'),
    ('Brain'),
    ('Colon'),
    ('Eye'),
    ('Heart'),
    ('Kidney'),
    ('Liver'),
    ('Lung'),
    ('Skeletal muscle'),
    ('Skin'),
    ('Vascular system');


-- expression_status: stores possible lacZ expression statuses, for normalization

CREATE TABLE IF NOT EXISTS expression_status (
    status_id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    status_name VARCHAR(50) NOT NULL UNIQUE
);

-- insert possible lacZ expressions

INSERT INTO expression_status (status_name)
VALUES
    ('No data'),
    ('ambiguous'),
    ('expression'),
    ('imageOnly'),
    ('no expression'),
    ('tissue not available');


/* lacz_expression: for each analysis, store tissues tested for lacZ expression and
their expression levels */

CREATE TABLE IF NOT EXISTS lacz_expression (
    analysis_record_id INT UNSIGNED NOT NULL,
    tissue_id INT UNSIGNED NOT NULL,
    status_id INT UNSIGNED NOT NULL,

    PRIMARY KEY (analysis_record_id, tissue_id),

    FOREIGN KEY (analysis_record_id)
        REFERENCES analysis_data(id),

    FOREIGN KEY (tissue_id)
        REFERENCES tissue(tissue_id),

    FOREIGN KEY (status_id)
        REFERENCES expression_status(status_id)
);

-- insert related info on lacz expression in each analysis

INSERT INTO lacz_expression (
    analysis_record_id,
    tissue_id,
    status_id
)
SELECT
    x.id,
    t.tissue_id,
    s.status_id
FROM (

    SELECT id, 'Blood' AS tissue_name,
           lacz_blood AS expression_value
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Brain', lacz_brain
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Colon', lacz_colon
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Eye', lacz_eye
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Heart', lacz_heart
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Kidney', lacz_kidney
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Liver', lacz_liver
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Lung', lacz_lung
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Skeletal muscle', lacz_skeletal_muscle
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Skin', lacz_skin
    FROM raw_analysis_data

    UNION ALL

    SELECT id, 'Vascular system', lacz_vascular_system
    FROM raw_analysis_data

) AS x
JOIN analysis_data AS a
    ON x.id = a.id
JOIN tissue AS t
    ON x.tissue_name = t.tissue_name
JOIN expression_status AS s
    ON TRIM(x.expression_value) = s.status_name
WHERE x.expression_value IS NOT NULL;


-- human_gene: stores human gene info

CREATE TABLE IF NOT EXISTS human_gene (
    hgnc_id VARCHAR(255) PRIMARY KEY,
    gene_symbol VARCHAR(255),
    gene_name VARCHAR(255)
);

-- insert human gene info

INSERT INTO human_gene (
    hgnc_id,
    gene_symbol,
    gene_name
)
SELECT DISTINCT
    TRIM(hgnc_ID_human),
    TRIM(human_gene_symbol),
    TRIM(human_gene_name)
FROM raw_disease_info
WHERE NULLIF(TRIM(hgnc_ID_human), '') IS NOT NULL;



-- disease: stores human disease names and respective disease ontology id

CREATE TABLE IF NOT EXISTS disease (
    do_id VARCHAR(255) PRIMARY KEY,
    disease_name VARCHAR(255)
);

-- insert human disease names and ids

INSERT INTO disease (
    do_id,
    disease_name
)
SELECT DISTINCT
    TRIM(DO_id_human),
    TRIM(DO_name_human)
FROM raw_disease_info
WHERE NULLIF(TRIM(DO_id_human), '') IS NOT NULL;


-- mouse_genotype: stores mouse genotype ids

CREATE TABLE IF NOT EXISTS mouse_genotype (
    genotype_key INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    mouse_genotype_id VARCHAR(255) NOT NULL UNIQUE
);

-- each row had multiple genotype ids. normalize them so each row has one value, and insert

INSERT INTO mouse_genotype (
    mouse_genotype_id
)
SELECT DISTINCT
    TRIM(jt.genotype_id)
FROM raw_disease_info AS d
CROSS JOIN JSON_TABLE(
    REPLACE(JSON_ARRAY(d.mouse_genotype_ID), '|', '","'),
    '$[*]' COLUMNS (
        genotype_id TEXT PATH '$'
    )
) AS jt
WHERE NULLIF(TRIM(jt.genotype_id), '') IS NOT NULL;


-- disease_association: store relation between human genes and diseases, and mouse genotypes

CREATE TABLE IF NOT EXISTS disease_association (
    association_id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    hgnc_id VARCHAR(255),
    do_id VARCHAR(255),
    gene_accession_id VARCHAR(255),
    genotype_key INT UNSIGNED,

    FOREIGN KEY (hgnc_id)
        REFERENCES human_gene(hgnc_id),

    FOREIGN KEY (do_id)
        REFERENCES disease(do_id),

    FOREIGN KEY (gene_accession_id)
        REFERENCES mouse_gene(gene_accession_id),

    FOREIGN KEY (genotype_key)
        REFERENCES mouse_genotype(genotype_key)
);

-- insert human genes, human diseases, and related mouse genes and genotypes

INSERT INTO disease_association (
    hgnc_id,
    do_id,
    gene_accession_id,
    genotype_key
)
SELECT DISTINCT
    h.hgnc_id,
    d.do_id,
    g.gene_accession_id,
    mg.genotype_key
FROM raw_disease_info AS di
LEFT JOIN human_gene AS h
    ON TRIM(di.hgnc_ID_human) = h.hgnc_id
LEFT JOIN disease AS d
    ON TRIM(di.DO_id_human) = d.do_id
LEFT JOIN mouse_gene AS g
    ON TRIM(di.mgi_mouse_gene_ID) = g.gene_accession_id
LEFT JOIN JSON_TABLE(
    REPLACE(JSON_ARRAY(di.mouse_genotype_ID), '|', '","'),
    '$[*]' COLUMNS (
        genotype_id TEXT PATH '$'
    )
) AS jt ON TRUE
LEFT JOIN mouse_genotype AS mg
    ON TRIM(jt.genotype_id) = mg.mouse_genotype_id;


-- gene_product: stores mouse gene product information for bespoke task

CREATE TABLE IF NOT EXISTS gene_product (
    product_id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    DB VARCHAR(255) NOT NULL,
    DB_object_id VARCHAR(255) NOT NULL,
    DB_object_symbol VARCHAR(255),
    DB_object_name VARCHAR(255),
    DB_object_synonym VARCHAR(255),
    DB_object_type VARCHAR(255),
    taxon VARCHAR(255),
    gene_accession_id VARCHAR(255),

    UNIQUE (DB, DB_object_id),

    FOREIGN KEY (gene_accession_id)
        REFERENCES mouse_gene(gene_accession_id)
);

-- insert gene product info

INSERT INTO gene_product (
    DB,
    DB_object_id,
    DB_object_symbol,
    DB_object_name,
    DB_object_synonym,
    DB_object_type,
    taxon,
    gene_accession_id
)
SELECT DISTINCT
    TRIM(p.DB),
    TRIM(p.DB_object_id),
    TRIM(p.DB_object_symbol),
    TRIM(p.DB_object_name),
    TRIM(p.DB_object_synonym),
    TRIM(p.DB_object_type),
    TRIM(p.taxon),
    g.gene_accession_id
FROM raw_protein_GO AS p
LEFT JOIN mouse_gene AS g
    ON TRIM(p.DB_object_symbol) = g.gene_symbol
WHERE NULLIF(TRIM(p.DB), '') IS NOT NULL
  AND NULLIF(TRIM(p.DB_object_id), '') IS NOT NULL;


-- go_term: stores gene ontology ids and their gene ontology categories (aspect)

CREATE TABLE IF NOT EXISTS go_term (
    GO_id VARCHAR(255) PRIMARY KEY,
    aspect VARCHAR(10)
);

-- insert GO ids and aspects

INSERT INTO go_term (
    GO_id,
    aspect
)
SELECT DISTINCT
    TRIM(GO_id),
    TRIM(aspect)
FROM raw_protein_GO
WHERE NULLIF(TRIM(GO_id), '') IS NOT NULL;



-- protein_GO: stores gene ontology associations for gene products

CREATE TABLE IF NOT EXISTS protein_GO (
    id INT UNSIGNED AUTO_INCREMENT PRIMARY KEY,
    product_id INT UNSIGNED NOT NULL,
    GO_id VARCHAR(255) NOT NULL,
    relation VARCHAR(255),
    DB_reference VARCHAR(255),
    evidence_code VARCHAR(255),
    with_from VARCHAR(255),
    date DATE,
    assigned_by VARCHAR(255),

    FOREIGN KEY (product_id)
        REFERENCES gene_product(product_id),

    FOREIGN KEY (GO_id)
        REFERENCES go_term(GO_id)
);

-- insert GO associations

INSERT INTO protein_GO (
    id,
    product_id,
    GO_id,
    relation,
    DB_reference,
    evidence_code,
    with_from,
    `date`,
    assigned_by
)
SELECT
    p.id,
    gp.product_id,
    gt.GO_id,
    TRIM(p.relation),
    TRIM(p.DB_reference),
    TRIM(p.evidence_code),
    TRIM(p.with_from),
    STR_TO_DATE(
        NULLIF(TRIM(p.`date`), ''),
        '%Y%m%d'
    ),
    TRIM(p.assigned_by)
FROM raw_protein_GO AS p
JOIN gene_product AS gp
    ON TRIM(p.DB) = gp.DB
    AND TRIM(p.DB_object_id) = gp.DB_object_id
JOIN go_term AS gt
    ON TRIM(p.GO_id) = gt.GO_id;


-- parameter_groups: stores the names parameter groups

CREATE TABLE IF NOT EXISTS parameter_groups (
    group_id INT AUTO_INCREMENT PRIMARY KEY,
    group_name VARCHAR(100) NOT NULL UNIQUE
);

-- insert group names

INSERT INTO parameter_groups (group_name)
VALUES
    ('Weight'),
    ('Images'),
    ('Brain'),
    ('Blood'),
    ('Cardiovascular'),
    ('Eye');

/* parameter_groups_mapping: stores parameters related to the parameter groups, 
and which group they're related to */

CREATE TABLE IF NOT EXISTS parameter_group_mapping (
    parameter_id VARCHAR(255) NOT NULL,
    group_id INT NOT NULL,

    PRIMARY KEY (parameter_id, group_id),

    FOREIGN KEY (parameter_id)
        REFERENCES impc_parameter(parameter_id),

    FOREIGN KEY (group_id)
        REFERENCES parameter_groups(group_id)
);

-- map parameters to groups according to manually chosen keywords found in parameter names

INSERT INTO parameter_group_mapping (
    parameter_id,
    group_id
)
SELECT DISTINCT
    p.parameter_id,
    g.group_id
FROM impc_parameter AS p
JOIN parameter_groups AS g
ON (
    g.group_name = 'Weight'
    AND LOWER(p.parameter_name) REGEXP
        'weight|Lean mass|Fat mass'
)
OR (
    g.group_name = 'Images'
    AND LOWER(p.parameter_name) REGEXP
        'image'
)
OR (
    g.group_name = 'Brain'
    AND LOWER(p.parameter_name) REGEXP
        'brain|cerebellum|hippocampus|cerebral|olfactory|thalamus|pineal'
)
OR (
    g.group_name = 'Blood'
    AND LOWER(p.parameter_name) REGEXP
        'blood|hemoglobin|platelet|neutrophil|lymphocyte|monocyte|eosinophil|basophil|luc|hematocrit'
)
OR (
    g.group_name = 'Cardiovascular'
    AND LOWER(p.parameter_name) REGEXP
        'heart|cardia|cardiovascular|aort|ventricular|arter|vena|pulmonary|valve'
)
OR (
    g.group_name = 'Eye'
    AND LOWER(p.parameter_name) REGEXP
        'eye|ocular|retina|cornea|pupil|lens|iris|optic|fundus|nuclear'
);