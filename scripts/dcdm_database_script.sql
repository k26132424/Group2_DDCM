CREATE DATABASE DCDM_database ;

USE DCDM_database;


CREATE TABLE IF NOT EXISTS `analysis_data` (
	`gene_accession_id` VARCHAR(255),
	`gene_symbol` VARCHAR(255),
	`allele_symbol` VARCHAR(255),
	`strain_name` VARCHAR(255),
	`parameter_id` VARCHAR(255),
	`pvalue` NUMERIC,
	`parameter_name` VARCHAR(255),
	`life_stage` VARCHAR(255),
	`lacz_blood` VARCHAR(255),
	`lacz_brain` VARCHAR(255),
	`lacz_colon` VARCHAR(255),
	`lacz_eye` VARCHAR(255),
	`lacz_heart` VARCHAR(255),
	`lacz_kidney` VARCHAR(255),
	`lacz_liver` VARCHAR(255),
	`lacz_lung` VARCHAR(255),
	`lacz_skeletal_muscle` VARCHAR(255),
	`lacz_skin` VARCHAR(255),
	`lacz_vascular_system` VARCHAR(255),
	`analysis_id` VARCHAR(255),
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	PRIMARY KEY(`id`)
);


CREATE TABLE IF NOT EXISTS `impc_procedure` (
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	`name` VARCHAR(255),
	`description` TEXT,
	`mandatory` VARCHAR(10),
	`parameter_origin_ID` INTEGER,
	PRIMARY KEY(`id`)
);


CREATE TABLE IF NOT EXISTS `impc_parameter_description` (
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	`parameter_origin_ID` INTEGER,
	`name` VARCHAR(255),
	`description` TEXT,
	`parameter_ID` VARCHAR(255),
	PRIMARY KEY(`id`)
);


CREATE TABLE IF NOT EXISTS `disease_info` (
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


CREATE TABLE IF NOT EXISTS `parameter_ids_junction` (
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	`parameter_ID` VARCHAR(255),
	PRIMARY KEY(`id`)
);

INSERT INTO `parameter_ids_junction` (`parameter_ID`)
SELECT DISTINCT `parameter_ID`
FROM `impc_parameter_description`
WHERE `parameter_ID` IS NOT NULL;

CREATE TABLE IF NOT EXISTS `protein_GO` (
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


CREATE TABLE IF NOT EXISTS `mouse_gene_symbols_junction` (
	`id` INTEGER UNSIGNED NOT NULL AUTO_INCREMENT,
	`gene_symbols_mouse` VARCHAR(255),
	PRIMARY KEY(`id`)
);

INSERT INTO mouse_gene_symbols_junction (gene_symbols_mouse)
SELECT DB_object_symbol
FROM protein_GO
WHERE DB_object_symbol IS NOT NULL
UNION
SELECT gene_symbol
FROM analysis_data
WHERE gene_symbol IS NOT NULL
UNION
SELECT mouse_gene_symbol
FROM disease_info
WHERE mouse_gene_symbol IS NOT NULL;

SELECT gene_symbols_mouse, COUNT(*) AS occurrences
FROM mouse_gene_symbols_junction
GROUP BY gene_symbols_mouse
HAVING COUNT(*) > 1;

ALTER TABLE impc_procedure
ADD UNIQUE (parameter_origin_ID);

ALTER TABLE `impc_parameter_description`
ADD FOREIGN KEY(`parameter_origin_ID`) REFERENCES `impc_procedure`(`parameter_origin_ID`)
ON UPDATE NO ACTION ON DELETE NO ACTION;

ALTER TABLE mouse_gene_symbols_junction
ADD UNIQUE (gene_symbols_mouse);

ALTER TABLE `analysis_data`
ADD FOREIGN KEY(`gene_symbol`) REFERENCES `mouse_gene_symbols_junction`(`gene_symbols_mouse`)
ON UPDATE NO ACTION ON DELETE NO ACTION;

ALTER TABLE disease_info
ADD FOREIGN KEY (mouse_gene_symbol) REFERENCES mouse_gene_symbols_junction (gene_symbols_mouse)
ON UPDATE NO ACTION ON DELETE NO ACTION;

ALTER TABLE `protein_go`
ADD FOREIGN KEY(`DB_object_symbol`) REFERENCES `mouse_gene_symbols_junction`(`gene_symbols_mouse`)
ON UPDATE NO ACTION ON DELETE NO ACTION;

SELECT parameter_ID, COUNT(*) AS occurrences
FROM parameter_ids_junction
GROUP BY parameter_ID
HAVING COUNT(*) > 1;

ALTER TABLE parameter_ids_junction
ADD UNIQUE (parameter_ID);

SELECT a.parameter_id, COUNT(*) AS occurrences
FROM analysis_data AS a
LEFT JOIN parameter_ids_junction AS p
    ON a.parameter_id = p.parameter_ID
WHERE p.parameter_ID IS NULL
AND a.parameter_id IS NOT NULL
GROUP BY a.parameter_id;

SELECT DISTINCT
    parameter_ID,
    LENGTH(parameter_ID) AS byte_length,
    CHAR_LENGTH(parameter_ID) AS character_length,
    HEX(parameter_ID) AS hex_value
FROM impc_parameter_description;

SELECT DISTINCT
    parameter_id,
    LENGTH(parameter_id) AS byte_length,
    CHAR_LENGTH(parameter_id) AS character_length,
    HEX(parameter_id) AS hex_value
FROM analysis_data;

UPDATE impc_parameter_description
SET parameter_ID = TRIM(parameter_ID)
WHERE HEX(parameter_ID) <> HEX(TRIM(parameter_ID));

SELECT DISTINCT d.parameter_ID
FROM impc_parameter_description AS d
LEFT JOIN parameter_ids_junction AS j
    ON d.parameter_ID = j.parameter_ID
WHERE j.parameter_ID IS NULL
AND d.parameter_ID IS NOT NULL;

INSERT INTO parameter_ids_junction (parameter_ID)
SELECT DISTINCT a.parameter_id
FROM analysis_data AS a
WHERE a.parameter_id IS NOT NULL
AND NOT EXISTS (
    SELECT 1
    FROM parameter_ids_junction AS j
    WHERE j.parameter_ID = a.parameter_id
);

ALTER TABLE `impc_parameter_description`
ADD FOREIGN KEY(`parameter_ID`) REFERENCES `parameter_ids_junction`(`parameter_ID`)
ON UPDATE NO ACTION ON DELETE NO ACTION;

ALTER TABLE `analysis_data`
ADD FOREIGN KEY(`parameter_id`) REFERENCES `parameter_ids_junction`(`parameter_ID`)
ON UPDATE NO ACTION ON DELETE NO ACTION;





CREATE TABLE parameter_groups (
    group_id INT AUTO_INCREMENT PRIMARY KEY,
    group_name VARCHAR(100) NOT NULL UNIQUE
);

INSERT INTO parameter_groups (group_name) 
VALUES ('Weight'), ('Images'), ('Brain'),
('Blood'), ('Cardiovascular'), ('Eye');

CREATE TABLE parameter_group_mapping (
    parameter_ID VARCHAR(100) NOT NULL,
    group_id INT NOT NULL,

    PRIMARY KEY (parameter_ID, group_id),

    FOREIGN KEY (parameter_ID)
        REFERENCES parameter_ids_junction (parameter_ID)
        ON UPDATE NO ACTION ON DELETE NO ACTION,

    FOREIGN KEY (group_id)
        REFERENCES parameter_groups (group_id)
        ON UPDATE NO ACTION ON DELETE NO ACTION
);




INSERT INTO parameter_group_mapping (parameter_ID, group_id)
SELECT DISTINCT p.parameter_ID, g.group_id
FROM impc_parameter_description AS p
JOIN parameter_groups AS g
ON (
    g.group_name = 'Weight'
    AND LOWER(p.name) REGEXP 'weight|body mass'
)
OR (
    g.group_name = 'Images'
    AND LOWER(p.name) REGEXP 'image'
)
OR (
    g.group_name = 'Brain'
    AND LOWER(p.name) REGEXP
        'brain|cerebellum|hippocampus|cerebral|olfactory|thalamus|pineal'
)
OR (
    g.group_name = 'Blood'
    AND LOWER(p.name) REGEXP
        'blood|hemoglobin|platelet|neutrophil|
lymphocyte|monocyte|eosinophil|basophil|LUC|hematocrit'
)
OR (
    g.group_name = 'Cardiovascular'
    AND LOWER(p.name) REGEXP
        'heart|cardia|cardiovascular|aort|ventricular|arter|vena|pulmonary|valve|'
)
OR (
    g.group_name = 'Eye'
    AND LOWER(p.name) REGEXP
        'eye|ocular|retina|cornea|pupil|lens|iris|optic|fundus|nuclear'
)

WHERE p.parameter_ID IS NOT NULL;

SELECT g.group_name,
       COUNT(m.parameter_ID) AS total_parameters
FROM parameter_groups AS g
LEFT JOIN parameter_group_mapping AS m
    ON g.group_id = m.group_id
GROUP BY g.group_id, g.group_name
ORDER BY total_parameters DESC;


