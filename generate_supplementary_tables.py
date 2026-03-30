"""
Generate Supplementary Tables S1-S19 for JHEP submission
Creates semantic-named Excel files from existing CSV data
"""

import pandas as pd
from pathlib import Path
import shutil

BASE_PATH = Path(r"D:\Tex\MASLD+OSA\MASLD_ALD")
OUTPUT_TABLES = BASE_PATH / "output" / "tables"
SUPP_DATA = BASE_PATH / "manuscript" / "submit_JHEP_Elsevier" / "supplementary_data"
SCST_SIGS = BASE_PATH / "output" / "data" / "scst_signatures"

SUPP_DATA.mkdir(parents=True, exist_ok=True)

TABLE_MAPPING = {
    "Table_S1_DEGs.xlsx": [
        ("MASLD DEGs", "DirectContrast_MASLD_vs_Control.csv"),
        ("ALD DEGs", "DirectContrast_ALD_vs_Control.csv"),
        ("MASLD_vs_ALD", "DirectContrast_MASLD_vs_ALD.csv"),
    ],
    "Table_S2_Brown_Module_Enrichment.xlsx": [
        ("GO_Enrichment", "GO_shared.csv"),
        ("GO_MASLD_only", "GO_MASLD_only.csv"),
        ("GO_ALD_only", "GO_ALD_only.csv"),
        ("KEGG_shared", "KEGG_shared.csv"),
        ("KEGG_MASLD_only", "KEGG_MASLD_only.csv"),
        ("KEGG_ALD_only", "KEGG_ALD_only.csv"),
    ],
    "Table_S3_Signature_Definitions.xlsx": None,  # 需要从 scst_signatures/*.txt 整合
    "Table_S4_MEbrown_Signature_Correlations.xlsx": [
        ("fgsea_MASLD_vs_Control", "fgsea_module_MASLD_vs_Control.csv"),
        ("fgsea_MASLD_vs_ALD", "fgsea_module_MASLD_vs_ALD.csv"),
        ("fgsea_AH_vs_Steatosis", "fgsea_module_AH_vs_Steatosis.csv"),
    ],
    "Table_S5_GSE240729_External_Trends.xlsx": [
        ("Signature_Trends", "GSE240729_signature_trend_by_stage.csv"),
        ("Hub_Directionality", "GSE240729_hub_directionality.csv"),
        ("Robustness_Summary", "GSE240729_external_robustness_summary.csv"),
    ],
    "Table_S6_Stage_Wise_Statistics.xlsx": [
        ("GSE126848_Scores", "GSE126848_brown_module_scores.csv"),
        ("GSE126848_Stats", "GSE126848_brown_module_stats.csv"),
        ("GSE126848_Summary", "GSE126848_brown_module_group_summary.csv"),
    ],
    "Table_S7_SingleCell_Spatial_Metrics.xlsx": [
        ("Cell_Scores_MASLD", "cell_scores_MASLD.csv"),
        ("Cell_Scores_ALD", "cell_scores_ALD.csv"),
        ("Cell_Scores_Comparison", "cell_scores_comparison.csv"),
    ],
    "Table_S8_APASL_Audit.xlsx": [
        ("APASL_Audit", "../manuscript/submit_HI_Springer/APASL_Audit_v2.csv"),
    ],
    "Table_S9_Virtual_KO_Results.xlsx": [
        ("Virtual_KO_Summary", "../output/results/28_scTenifoldKnk_virtualKO/virtualKO_signature_enrichment_summary.csv"),
        ("Virtual_KO_Detail", "../output/results/28_scTenifoldKnk_virtualKO/virtualKO_signature_enrichment_detail.csv"),
    ],
    "Table_S10_Clinical_Themes.xlsx": None,  # 需手动准备
    "Table_S11_DEG_Threshold_Sensitivity.xlsx": [
        ("DEG_Threshold_Sensitivity", "../output/revision_sensitivity/tables/DEG_threshold_sensitivity_summary.csv"),
        ("Shared_Genes", "../output/revision_sensitivity/tables/DEG_threshold_sensitivity_shared_genes.csv"),
    ],
    "Table_S12_Preservation_Sensitivity.xlsx": [
        ("GSE142530_Preservation", "GSE142530_sameplatform_preservation_summary.csv"),
    ],
    "Table_S13_External_AH_Bulk_Summary.xlsx": [
        ("AH_Bulk_Score_Summary", "AH_external_bulk_score_summary.csv"),
        ("AH_Bulk_Hub_Summary", "AH_external_bulk_hub_gene_summary.csv"),
        ("AH_Bulk_Direction_Concordance", "AH_external_bulk_brown_direction_concordance.csv"),
    ],
    "Table_S14_Hub_Gene_Directionality.xlsx": [
        ("Hub_Directionality", "AH_external_bulk_hub_gene_summary.csv"),
    ],
    "Table_S15_Same_Platform_Preservation.xlsx": [
        ("GSE142530_Preservation", "GSE142530_sameplatform_preservation_summary.csv"),
    ],
    "Table_S16_GSE270042_Longitudinal_Scores.xlsx": [
        ("Score_Summary", "GSE270042_longitudinal_score_summary.csv"),
        ("Scores_by_Patient", "GSE270042_longitudinal_brown_scores_by_patient.csv"),
        ("Scores_by_Sample", "GSE270042_longitudinal_brown_scores_by_sample.csv"),
    ],
    "Table_S17_GSE270042_Hub_Genes.xlsx": [
        ("Hub_Summary", "GSE270042_longitudinal_hub_summary.csv"),
    ],
    "Table_S18_GSE270042_Directionality.xlsx": [
        ("Direction_Summary", "GSE270042_longitudinal_brown_direction_summary.csv"),
    ],
    "Table_S19_Shared_Brown_Core_28Genes.xlsx": [
        ("Brown_Core_28Genes", "../output/data/Table_S19_BrownCore28.csv"),
    ],
}


def create_table_s3_signatures():
    """Create Table S3: Signature Definitions from scst_signatures files"""
    output_path = SUPP_DATA / "Table_S3_Signature_Definitions.xlsx"
    
    signatures_data = []
    
    gmt_file = SCST_SIGS / "scst_projection_signatures.gmt"
    if gmt_file.exists():
        with open(gmt_file, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 3:
                    sig_name = parts[0]
                    sig_desc = parts[1] if parts[1] != "NA" else ""
                    genes = parts[2:]
                    signatures_data.append({
                        'Signature_Name': sig_name,
                        'Description': sig_desc,
                        'Gene_Count': len(genes),
                        'Genes': ', '.join(genes[:10]) + ('...' if len(genes) > 10 else '')
                    })
    
    txt_files = list(SCST_SIGS.glob("*.txt"))
    for txt_file in txt_files:
        with open(txt_file, 'r') as f:
            genes = [line.strip() for line in f if line.strip()]
        sig_name = txt_file.stem
        existing = [s for s in signatures_data if s['Signature_Name'] == sig_name]
        if not existing:
            signatures_data.append({
                'Signature_Name': sig_name,
                'Description': '',
                'Gene_Count': len(genes),
                'Genes': ', '.join(genes[:10]) + ('...' if len(genes) > 10 else '')
            })
    
    if signatures_data:
        df = pd.DataFrame(signatures_data)
        with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
            df.to_excel(writer, sheet_name='Signature_Summary', index=False)
            
            for _, row in df.iterrows():
                sig_name = row['Signature_Name'][:31]
                gmt_match = [l for l in open(gmt_file).readlines() if l.startswith(row['Signature_Name'] + '\t')]
                if gmt_match:
                    genes = gmt_match[0].strip().split('\t')[2:]
                    gene_df = pd.DataFrame({'Gene': genes})
                    gene_df.to_excel(writer, sheet_name=sig_name, index=False)
        
        print(f"  [OK] Table S3: {len(signatures_data)} signatures")
        return True
    else:
        print(f"  [ERROR] No signature data found")
        return False


def create_table_s10_clinical_themes():
    """Create Table S10: Clinical Themes (manually curated content)"""
    output_path = SUPP_DATA / "Table_S10_Clinical_Themes.xlsx"
    
    themes_data = [
        {
            'Theme': 'EASL 2024: MASLD Definition',
            'Clinical_Context': 'MASLD encompasses steatosis with metabolic dysfunction; ALD requires alcohol threshold',
            'Study_Provides': 'Transcriptomic boundary signature (brown module) that distinguishes MASLD-spectrum from AH-dominant ALD',
            'Study_Does_Not_Establish': 'Causal mechanism or diagnostic threshold for MetALD classification'
        },
        {
            'Theme': 'ACG 2024: Fibrosis Assessment',
            'Clinical_Context': 'Non-invasive fibrosis assessment (FIB-4, ELF) recommended for risk stratification',
            'Study_Provides': 'Molecular correlates of fibrosis signature enrichment across MASLD-ALD spectrum',
            'Study_Does_Not_Establish': 'Clinical utility of transcriptomic signature for individual patient fibrosis prediction'
        },
        {
            'Theme': 'APASL 2025: Alcohol Threshold',
            'Clinical_Context': 'Alcohol consumption thresholds for ALD diagnosis vary by guideline',
            'Study_Provides': 'Cross-etiology shared transcriptomic programs at the MASLD-ALD boundary',
            'Study_Does_Not_Establish': 'Optimal alcohol threshold for distinguishing MASLD from ALD'
        },
        {
            'Theme': 'EASL 2024: Therapeutic Emphasis',
            'Clinical_Context': 'Lifestyle modification and pharmacotherapy for MASLD; abstinence for ALD',
            'Study_Provides': 'Directional perturbation support for hub genes (AQP1, LTBP2, EFEMP1) as potential targets',
            'Study_Does_Not_Establish': 'Therapeutic efficacy or clinical trial readiness of identified targets'
        }
    ]
    
    df = pd.DataFrame(themes_data)
    df.to_excel(output_path, index=False)
    print(f"  [OK] Table S10: {len(themes_data)} clinical themes")
    return True


def resolve_csv_path(csv_file: str) -> Path:
    """Resolve CSV file path, handling both relative and absolute paths"""
    if csv_file.startswith("../"):
        relative_path = csv_file.replace("../", "")
        return BASE_PATH / relative_path
    else:
        return OUTPUT_TABLES / csv_file


def create_excel_from_csvs(output_file: str, csv_mappings: list):
    """Create multi-sheet Excel file from CSV sources"""
    output_path = SUPP_DATA / output_file
    
    if csv_mappings is None:
        print(f"  [SKIP] {output_file} - No source mapping defined")
        return False
    
    try:
        with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
            for sheet_name, csv_file in csv_mappings:
                csv_path = resolve_csv_path(csv_file)
                if csv_path.exists():
                    df = pd.read_csv(csv_path)
                    df.to_excel(writer, sheet_name=sheet_name[:31], index=False)
                    print(f"  [OK] {sheet_name}: {len(df)} rows")
                else:
                    print(f"  [WARN] Missing: {csv_file} (resolved: {csv_path})")
                    pd.DataFrame({'Note': [f'Source file {csv_file} not found']}).to_excel(
                        writer, sheet_name=sheet_name[:31], index=False
                    )
        return True
    except Exception as e:
        print(f"  [ERROR] {output_file}: {e}")
        return False


def create_placeholder_table(output_file: str, description: str):
    """Create placeholder Excel file for tables needing manual preparation"""
    output_path = SUPP_DATA / output_file
    
    df = pd.DataFrame({
        'Note': [f'This table requires manual preparation'],
        'Description': [description],
                'Status': ['Placeholder - needs data']
            })
    
    try:
        df.to_excel(output_path, index=False)
        print(f"  [PLACEHOLDER] {output_file}")
        return True
    except Exception as e:
        print(f"  [ERROR] {output_file}: {e}")
        return False


def main():
    print("=" * 60)
    print("Generating Supplementary Tables S1-S19")
    print("=" * 60)
    print(f"Source: {OUTPUT_TABLES}")
    print(f"Output: {SUPP_DATA}")
    print()
    
    success_count = 0
    skip_count = 0
    
    for output_file, csv_mappings in TABLE_MAPPING.items():
        print(f"\n{output_file}:")
        if csv_mappings:
            if create_excel_from_csvs(output_file, csv_mappings):
                success_count += 1
        elif "S3" in output_file:
            if create_table_s3_signatures():
                success_count += 1
            else:
                skip_count += 1
        elif "S10" in output_file:
            if create_table_s10_clinical_themes():
                success_count += 1
            else:
                skip_count += 1
        else:
            skip_count += 1
            print(f"  [MANUAL] Requires manual preparation")
    
    print("\n" + "=" * 60)
    print(f"Summary: {success_count} generated, {skip_count} need manual preparation")
    print("=" * 60)
    
    print("\nFiles created in:", SUPP_DATA)


if __name__ == "__main__":
    main()
