-- ============================================================
-- 最终版：提取体外循环手术患者（is_cpb=1）的临床数据
-- 包含：LVEF、APACHE III 评分、NYHA 分级、Killip 分级
-- 时间窗口：ICU 入室后 0-6 小时
-- 修改：高乳酸血症阈值 3.0；AKI 定义包含肌酐标准 + CRRT
-- 修复：tmp_apache/tmp_nyha/tmp_lvef/tmp_killip 去重并过滤 NULL
-- ============================================================

-- 第一步：构建基础患者集（限定年份≥2010，年龄≥18）
DROP TABLE IF EXISTS tmp_pat_base;
CREATE TEMP TABLE tmp_pat_base AS
SELECT
    p.subject_id,
    a.hadm_id,
    i.stay_id,
    p.gender,
    p.anchor_age AS age,
    a.race,
    a.hospital_expire_flag,
    i.intime AS icu_intime,
    i.outtime AS icu_outtime,
    ROUND(CAST(EXTRACT(EPOCH FROM i.outtime - i.intime) / 86400.0 AS NUMERIC), 2) AS icu_los_days,
    ROUND(CAST(EXTRACT(EPOCH FROM a.dischtime - a.admittime) / 86400.0 AS NUMERIC), 2) AS hosp_los_days,
    a.admittime,
    ROW_NUMBER() OVER(PARTITION BY a.hadm_id ORDER BY i.intime) AS icu_seq
FROM mimiciv_hosp.patients p
JOIN mimiciv_hosp.admissions a ON p.subject_id = a.subject_id
JOIN mimiciv_icu.icustays i ON a.hadm_id = i.hadm_id
WHERE p.anchor_age >= 18 ;

CREATE INDEX idx_tmp_pat_base_hadm ON tmp_pat_base (hadm_id);
CREATE INDEX idx_tmp_pat_base_stay ON tmp_pat_base (stay_id);
CREATE INDEX idx_tmp_pat_base_subject ON tmp_pat_base (subject_id);

-- 第二步：乳酸峰值（ICU 入室后 6 小时内）
DROP TABLE IF EXISTS tmp_lactate;
CREATE TEMP TABLE tmp_lactate AS
SELECT 
    i.stay_id,
    MAX(
        CASE 
            WHEN ce.valuenum IS NOT NULL THEN 
                CASE 
                    WHEN ce.itemid = 225667 THEN
                        CASE 
                            WHEN ce.valueuom = 'mg/dL' THEN ce.valuenum / 9.0
                            WHEN ce.valueuom = 'mmol/L' AND ce.valuenum BETWEEN 0.2 AND 50 THEN ce.valuenum
                            WHEN ce.valueuom IS NULL AND ce.valuenum BETWEEN 0.2 AND 50 THEN ce.valuenum
                            WHEN ce.valuenum BETWEEN 0.2 AND 12 THEN ce.valuenum
                            ELSE NULL
                        END
                    WHEN ce.itemid = 225668 THEN
                        CASE 
                            WHEN ce.valueuom = 'mg/dL' THEN ce.valuenum / 9.0
                            WHEN ce.valueuom = 'mmol/L' AND ce.valuenum BETWEEN 0.2 AND 50 THEN ce.valuenum
                            WHEN ce.valueuom IS NULL AND ce.valuenum BETWEEN 0.2 AND 50 THEN ce.valuenum
                            WHEN ce.valuenum BETWEEN 0.2 AND 50 THEN ce.valuenum
                            ELSE NULL
                        END
                    ELSE NULL
                END
            WHEN le.valuenum IS NOT NULL THEN 
                CASE 
                    WHEN le.valueuom = 'mg/dL' THEN le.valuenum / 9.0
                    WHEN le.valueuom = 'mmol/L' AND le.valuenum BETWEEN 0.2 AND 50 THEN le.valuenum
                    WHEN le.valueuom IS NULL AND le.valuenum BETWEEN 0.2 AND 50 THEN le.valuenum
                    WHEN le.valuenum BETWEEN 0.2 AND 12 THEN le.valuenum
                    ELSE NULL
                END
            ELSE NULL
        END
    ) AS lac_peak_icu_mmol
FROM tmp_pat_base i
LEFT JOIN mimiciv_icu.chartevents ce 
    ON i.stay_id = ce.stay_id 
    AND ce.itemid IN (225667, 225668)
    AND ce.valuenum IS NOT NULL 
    AND ce.valuenum > 0.2
    AND ce.valuenum < 1000
    AND ce.charttime BETWEEN i.icu_intime AND i.icu_intime + INTERVAL '6 hours'
LEFT JOIN mimiciv_hosp.labevents le 
    ON i.hadm_id = le.hadm_id 
    AND le.itemid IN (50813, 51217)
    AND le.valuenum IS NOT NULL 
    AND le.valuenum BETWEEN 0.2 AND 50
    AND le.charttime BETWEEN i.icu_intime AND i.icu_intime + INTERVAL '6 hours'
GROUP BY i.stay_id;

CREATE INDEX idx_tmp_lactate_stay ON tmp_lactate (stay_id);

-- 第三步：左室射血分数（LVEF %）—— 修复：过滤 NULL hadm_id 并按 hadm_id 去重
DROP TABLE IF EXISTS tmp_lvef;
CREATE TEMP TABLE tmp_lvef AS
WITH lvef_raw AS (
    SELECT 
        subject_id,
        hadm_id,
        (regexp_match(text, '(LVEF|Ejection Fraction|EF)\s*[=:]*\s*([0-9]{1,3})', 'i'))[2] AS lvef_str
    FROM mimiciv_note.radiology
    WHERE text ~* 'lvef|ejection fraction|ef [0-9]'
      AND hadm_id IS NOT NULL
    UNION ALL
    SELECT 
        subject_id,
        hadm_id,
        (regexp_match(text, '(LVEF|Ejection Fraction|EF)\s*[=:]*\s*([0-9]{1,3})', 'i'))[2] AS lvef_str
    FROM mimiciv_note.discharge
    WHERE text ~* 'lvef|ejection fraction|ef [0-9]'
      AND hadm_id IS NOT NULL
)
SELECT 
    subject_id,
    hadm_id,
    MIN(CAST(lvef_str AS NUMERIC)) AS lvef_percent
FROM lvef_raw
WHERE lvef_str IS NOT NULL 
  AND CAST(lvef_str AS NUMERIC) BETWEEN 10 AND 100
GROUP BY subject_id, hadm_id;

CREATE INDEX idx_tmp_lvef_hadm ON tmp_lvef (hadm_id);

-- 第四步：APACHE III 评分—— 修复：按 hadm_id 取最大值去重
DROP TABLE IF EXISTS tmp_apache;
CREATE TEMP TABLE tmp_apache AS
SELECT 
    subject_id,
    hadm_id,
    MAX(apsiii) AS apache_score
FROM mimiciv_derived.apsiii
WHERE apsiii IS NOT NULL
GROUP BY subject_id, hadm_id;

CREATE INDEX idx_tmp_apache_hadm ON tmp_apache (hadm_id);

-- 第五步：NYHA 分级—— 修复：过滤 NULL hadm_id 并按 hadm_id 去重
DROP TABLE IF EXISTS tmp_nyha;
CREATE TEMP TABLE tmp_nyha AS
WITH nyha_raw AS (
    SELECT 
        subject_id,
        hadm_id,
        (regexp_match(text, '(NYHA)\s*(?:class\s*)?([I|II|III|IV]+)', 'i'))[2] AS nyha_str
    FROM mimiciv_note.radiology
    WHERE text ~* 'nyha' AND hadm_id IS NOT NULL
    UNION ALL
    SELECT 
        subject_id,
        hadm_id,
        (regexp_match(text, '(NYHA)\s*(?:class\s*)?([I|II|III|IV]+)', 'i'))[2] AS nyha_str
    FROM mimiciv_note.discharge
    WHERE text ~* 'nyha' AND hadm_id IS NOT NULL
)
SELECT 
    subject_id,
    hadm_id,
    MAX(
        CASE UPPER(nyha_str)
            WHEN 'I'   THEN 1
            WHEN 'II'  THEN 2
            WHEN 'III' THEN 3
            WHEN 'IV'  THEN 4
            ELSE NULL
        END
    ) AS nyha_class
FROM nyha_raw
WHERE nyha_str IS NOT NULL
GROUP BY subject_id, hadm_id;

CREATE INDEX idx_tmp_nyha_hadm ON tmp_nyha (hadm_id);

-- 第六步：Killip 分级—— 预防性修复：过滤 NULL hadm_id 并按 hadm_id 去重
DROP TABLE IF EXISTS tmp_killip;
CREATE TEMP TABLE tmp_killip AS
WITH killip_raw AS (
    SELECT 
        subject_id,
        hadm_id,
        (regexp_match(text, '(Killip)\s*(?:class\s*)?([I|II|III|IV]+)', 'i'))[2] AS killip_str
    FROM mimiciv_note.radiology
    WHERE text ~* 'killip' AND hadm_id IS NOT NULL
    UNION ALL
    SELECT 
        subject_id,
        hadm_id,
        (regexp_match(text, '(Killip)\s*(?:class\s*)?([I|II|III|IV]+)', 'i'))[2] AS killip_str
    FROM mimiciv_note.discharge
    WHERE text ~* 'killip' AND hadm_id IS NOT NULL
)
SELECT 
    subject_id,
    hadm_id,
    MAX(
        CASE UPPER(killip_str)
            WHEN 'I'   THEN 1
            WHEN 'II'  THEN 2
            WHEN 'III' THEN 3
            WHEN 'IV'  THEN 4
            ELSE NULL
        END
    ) AS killip_class
FROM killip_raw
WHERE killip_str IS NOT NULL
GROUP BY subject_id, hadm_id;

CREATE INDEX idx_tmp_killip_hadm ON tmp_killip (hadm_id);

-- 第七步：血管活性药物（6小时内）
DROP TABLE IF EXISTS tmp_vaso;
CREATE TEMP TABLE tmp_vaso AS
SELECT 
    i.stay_id,
    MAX(CASE WHEN iv.itemid = 221653 AND iv.rate >= 5 THEN iv.rate ELSE 0 END) AS dopamine_max,
    MAX(CASE WHEN iv.itemid = 221654 AND iv.rate >= 5 THEN iv.rate ELSE 0 END) AS dobutamine_max,
    MAX(CASE WHEN iv.itemid = 221289 THEN iv.rate ELSE 0 END) AS epinephrine_max,
    MAX(CASE WHEN iv.itemid = 221906 THEN iv.rate ELSE 0 END) AS norepinephrine_max,
    MAX(CASE WHEN iv.itemid = 221986 THEN iv.rate ELSE 0 END) AS milrinone_max,
    MAX(CASE WHEN iv.itemid = 222315 
             THEN (iv.rate / 60.0) / NULLIF(iv.patientweight, 0) 
             ELSE 0 END) AS vasopressin_max
FROM tmp_pat_base i
LEFT JOIN mimiciv_icu.inputevents iv 
    ON i.stay_id = iv.stay_id
    AND iv.itemid IN (221653,221654,221289,221906,221986,222315)
    AND iv.starttime BETWEEN i.icu_intime AND i.icu_intime + INTERVAL '6 hours'
GROUP BY i.stay_id;

CREATE INDEX idx_tmp_vaso_stay ON tmp_vaso (stay_id);

-- 第八步：合并症（ICD 诊断）
DROP TABLE IF EXISTS tmp_comorbidity;
CREATE TEMP TABLE tmp_comorbidity AS
SELECT subject_id,
    MAX(CASE WHEN (icd_version=9 AND icd_code LIKE '401%') OR (icd_version=10 AND icd_code LIKE 'I10%') THEN 1 ELSE 0 END) AS hypertension,
    MAX(CASE WHEN (icd_version=9 AND icd_code LIKE '250%') OR (icd_version=10 AND icd_code LIKE 'E10%') OR (icd_version=10 AND icd_code LIKE 'E11%') THEN 1 ELSE 0 END) AS diabetes,
    MAX(CASE WHEN (icd_version=9 AND icd_code LIKE '496%') OR (icd_version=10 AND icd_code LIKE 'J44%') THEN 1 ELSE 0 END) AS copd,
    MAX(CASE WHEN (icd_version=9 AND icd_code LIKE '585%') OR (icd_version=10 AND icd_code LIKE 'N18%') THEN 1 ELSE 0 END) AS ckd,
    MAX(CASE WHEN (icd_version=9 AND icd_code LIKE '414%') OR (icd_version=10 AND icd_code LIKE 'I25%') THEN 1 ELSE 0 END) AS cad
FROM mimiciv_hosp.diagnoses_icd 
GROUP BY subject_id;

CREATE INDEX idx_tmp_comorbidity_subject ON tmp_comorbidity (subject_id);

-- 第九步：手术分类（仅 ICD 代码）
DROP TABLE IF EXISTS tmp_surgery;
CREATE TEMP TABLE tmp_surgery AS
WITH surgery_icd AS (
    SELECT 
        subject_id,
        hadm_id,
        MAX(CASE 
            WHEN (icd_version = 9 AND icd_code BETWEEN '3500' AND '3999')
                 OR (icd_version = 10 AND icd_code LIKE '02%')
            THEN 1 ELSE 0 END) AS cardiac_surgery_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code BETWEEN '3611' AND '3619')
                  OR (icd_version = 10 AND icd_code LIKE '021%')
            THEN 1 ELSE 0 END) AS cabg_flag,
        0 AS opcabg_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code BETWEEN '3500' AND '3539')
                  OR (icd_version = 10 AND (icd_code LIKE '02R%' OR icd_code LIKE '02U%' OR icd_code LIKE '02V%'))
            THEN 1 ELSE 0 END) AS valve_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code IN ('3804','3814','3834','3844','3971'))
                  OR (icd_version = 10 AND icd_code LIKE '02A%')
            THEN 1 ELSE 0 END) AS aortic_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code BETWEEN '3540' AND '3599')
            THEN 1 ELSE 0 END) AS congenital_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code IN ('3733','3734'))
                  OR (icd_version = 10 AND icd_code LIKE '025%')
            THEN 1 ELSE 0 END) AS ablation_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code = '3961')
                  OR (icd_version = 10 AND icd_code LIKE '5A15%')
            THEN 1 ELSE 0 END) AS ecmo_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code IN ('3505','3506'))
                  OR (icd_version = 10 AND icd_code LIKE '02RF%')
            THEN 1 ELSE 0 END) AS tavr_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code IN ('3731','3732'))
                  OR (icd_version = 10 AND icd_code LIKE '02B%')
            THEN 1 ELSE 0 END) AS pericardium_flag,
        MAX(CASE WHEN (icd_version = 9 AND icd_code BETWEEN '3700' AND '3799')
                  AND icd_code NOT IN ('3731','3732','3733','3734')
            THEN 1 ELSE 0 END) AS other_special_flag
    FROM mimiciv_hosp.procedures_icd
    WHERE icd_code IS NOT NULL
    GROUP BY subject_id, hadm_id
),
surgery_final AS (
    SELECT 
        subject_id,
        hadm_id,
        CASE 
            WHEN cabg_flag = 1 AND valve_flag = 1 THEN 'CABG_Valve'
            WHEN cabg_flag = 1 THEN 'CABG'
            WHEN valve_flag = 1 THEN 'Valve'
            WHEN aortic_flag = 1 THEN 'Aortic'
            WHEN congenital_flag = 1 THEN 'Congenital'
            WHEN ablation_flag = 1 THEN 'Ablation'
            WHEN ecmo_flag = 1 THEN 'ECMO'
            WHEN tavr_flag = 1 THEN 'TAVR'
            WHEN pericardium_flag = 1 THEN 'Pericardium'
            WHEN other_special_flag = 1 THEN 'Other_Special'
            ELSE 'Other_Cardiac'
        END AS surgery_type,
        CASE 
            WHEN cabg_flag = 1 AND opcabg_flag = 0 THEN 1
            WHEN valve_flag = 1 OR aortic_flag = 1 OR congenital_flag = 1 THEN 1
            ELSE 0
        END AS is_cpb
    FROM surgery_icd
    WHERE cardiac_surgery_flag = 1
)
SELECT * FROM surgery_final;

CREATE INDEX idx_tmp_surgery_hadm ON tmp_surgery (hadm_id);

-- 第十步：BMI
DROP TABLE IF EXISTS tmp_bmi;
CREATE TEMP TABLE tmp_bmi AS
WITH weight_height AS (
    SELECT 
        stay_id,
        COALESCE(MAX(CASE WHEN itemid = 226512 AND valuenum BETWEEN 30 AND 300 THEN valuenum END),
                 MAX(CASE WHEN itemid = 224639 AND valuenum BETWEEN 30 AND 300 THEN valuenum END)) AS weight_kg,
        MAX(CASE WHEN itemid = 226707 AND valuenum BETWEEN 20 AND 90 THEN valuenum * 2.54 END) AS height_cm
    FROM mimiciv_icu.chartevents
    WHERE itemid IN (226512,224639,226707) AND valuenum IS NOT NULL
    GROUP BY stay_id
)
SELECT 
    stay_id,
    CASE 
        WHEN weight_kg IS NOT NULL AND height_cm IS NOT NULL 
        THEN ROUND(CAST(weight_kg / ((height_cm/100.0) * (height_cm/100.0)) AS NUMERIC), 1) 
        ELSE NULL 
    END AS bmi
FROM weight_height;

CREATE INDEX idx_tmp_bmi_stay ON tmp_bmi (stay_id);

-- 第十一步：肌酐（术前和术后峰值）
DROP TABLE IF EXISTS tmp_creatinine;
CREATE TEMP TABLE tmp_creatinine AS
SELECT 
    sub.subject_id,
    sub.hadm_id,
    sub.creatinine_preop,
    pcr.creatinine_max_post
FROM (
    SELECT le.subject_id, le.hadm_id, le.valuenum AS creatinine_preop,
           ROW_NUMBER() OVER (PARTITION BY le.subject_id, le.hadm_id ORDER BY le.charttime DESC) AS rn
    FROM mimiciv_hosp.labevents le
    JOIN mimiciv_hosp.admissions a ON le.hadm_id = a.hadm_id
    WHERE le.itemid = 50912 AND le.valuenum > 0.3
      AND le.charttime <= a.admittime AND le.charttime >= a.admittime - INTERVAL '30 days'
) sub
LEFT JOIN (
    SELECT i.hadm_id, MAX(l.valuenum) AS creatinine_max_post
    FROM mimiciv_icu.icustays i
    JOIN mimiciv_hosp.labevents l ON i.hadm_id = l.hadm_id
    WHERE l.itemid = 50912 AND l.valuenum > 0.2
      AND l.charttime > i.intime AND l.charttime <= i.intime + INTERVAL '30 days'
    GROUP BY i.hadm_id
) pcr ON sub.hadm_id = pcr.hadm_id
WHERE sub.rn = 1;

CREATE INDEX idx_tmp_creatinine_hadm ON tmp_creatinine (hadm_id);

-- 【新增】第十二步：CRRT（肾脏替代治疗）从衍生视图获取
DROP TABLE IF EXISTS tmp_rrt;
CREATE TEMP TABLE tmp_rrt AS
SELECT
    ie.subject_id,
    ie.hadm_id,
    ie.stay_id,
    MAX(rrt.dialysis_present) AS dialysis_present   -- 1 表示接受了 RRT
FROM mimiciv_icu.icustays ie
LEFT JOIN mimiciv_derived.rrt rrt ON ie.stay_id = rrt.stay_id
GROUP BY ie.subject_id, ie.hadm_id, ie.stay_id;

CREATE INDEX idx_tmp_rrt_stay ON tmp_rrt (stay_id);

-- 第十三步：机械通气时长（小时）
DROP TABLE IF EXISTS tmp_vent;
CREATE TEMP TABLE tmp_vent AS
SELECT stay_id, SUM(EXTRACT(EPOCH FROM endtime - starttime)/3600) AS ventilation_hours
FROM mimiciv_icu.procedureevents 
WHERE itemid = 225792 
GROUP BY stay_id;

CREATE INDEX idx_tmp_vent_stay ON tmp_vent (stay_id);

-- ============================================================
-- 优化版：按 subject_id 去重，保留首次入院（患者级分析）
-- ============================================================

-- 创建去重后的患者基础信息临时表
DROP TABLE IF EXISTS tmp_patient_first;
CREATE TEMP TABLE tmp_patient_first AS
SELECT DISTINCT ON (b.subject_id) 
       b.subject_id,
       b.hadm_id,
       b.stay_id,
       b.gender,
       b.age,
       b.race,
       b.hospital_expire_flag,
       b.icu_los_days,
       b.hosp_los_days,
       b.icu_intime,
       b.admittime,
       s.surgery_type,
       s.is_cpb
FROM tmp_pat_base b
INNER JOIN tmp_surgery s ON b.hadm_id = s.hadm_id
WHERE b.icu_seq = 1
  AND s.is_cpb = 1
ORDER BY b.subject_id, b.admittime ASC;

CREATE INDEX idx_tmp_patient_first_subject ON tmp_patient_first (subject_id);
CREATE INDEX idx_tmp_patient_first_hadm ON tmp_patient_first (hadm_id);
CREATE INDEX idx_tmp_patient_first_stay ON tmp_patient_first (stay_id);

-- ============================================================
-- 最终查询（患者级数据，行数应等于 tmp_patient_first 行数）
-- ============================================================
SELECT
    b.subject_id, 
    b.gender, 
    b.age, 
    b.hadm_id, 
    b.stay_id, 
    b.race,
    b.hospital_expire_flag, 
    b.icu_los_days, 
    b.hosp_los_days,
    l.lac_peak_icu_mmol,
    CASE WHEN l.lac_peak_icu_mmol > 3.0 THEN 1 ELSE 0 END AS hyperlactatemia_icu,
    lv.lvef_percent,
    ap.apache_score,
    ny.nyha_class,
    ki.killip_class,
    v.dopamine_max, 
    v.dobutamine_max, 
    v.epinephrine_max, 
    v.norepinephrine_max, 
    v.milrinone_max, 
    v.vasopressin_max,
    ROUND(CAST(
        COALESCE(v.dopamine_max,0) + COALESCE(v.dobutamine_max,0) +
        COALESCE(v.epinephrine_max,0)*100 + COALESCE(v.norepinephrine_max,0)*100 +
        COALESCE(v.milrinone_max,0)*10 + COALESCE(v.vasopressin_max,0)*10000 
    AS NUMERIC), 2) AS VIS_max,
    vt.ventilation_hours,
    bmi.bmi,
    cr.creatinine_preop, 
    cr.creatinine_max_post,
    -- AKI 定义：肌酐标准 OR 接受 CRRT
    CASE 
        WHEN (cr.creatinine_preop IS NOT NULL AND cr.creatinine_max_post IS NOT NULL 
              AND ((cr.creatinine_max_post - cr.creatinine_preop) >= 0.3 
                   OR cr.creatinine_max_post >= cr.creatinine_preop * 1.5))
             OR (rrt.dialysis_present = 1) 
        THEN 1 
        ELSE 0 
    END AS AKI,
    b.hospital_expire_flag AS hospital_death,
    COALESCE(c.hypertension,0) AS hypertension,
    COALESCE(c.diabetes,0) AS diabetes,
    COALESCE(c.copd,0) AS copd,
    COALESCE(c.ckd,0) AS ckd,
    COALESCE(c.cad,0) AS cad,
    b.surgery_type,
    b.is_cpb
FROM tmp_patient_first b
INNER JOIN tmp_lactate l ON b.stay_id = l.stay_id
LEFT JOIN tmp_lvef lv ON b.hadm_id = lv.hadm_id
LEFT JOIN tmp_apache ap ON b.hadm_id = ap.hadm_id
LEFT JOIN tmp_nyha ny ON b.hadm_id = ny.hadm_id
LEFT JOIN tmp_killip ki ON b.hadm_id = ki.hadm_id
LEFT JOIN tmp_vaso v ON b.stay_id = v.stay_id
LEFT JOIN tmp_comorbidity c ON b.subject_id = c.subject_id
LEFT JOIN tmp_bmi bmi ON b.stay_id = bmi.stay_id
LEFT JOIN tmp_creatinine cr ON b.hadm_id = cr.hadm_id
LEFT JOIN tmp_rrt rrt ON b.stay_id = rrt.stay_id
LEFT JOIN tmp_vent vt ON b.stay_id = vt.stay_id;