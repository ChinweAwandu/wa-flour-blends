"""Paths and data sources.

Everything the pipeline reads or writes is named in this one file, so a reader
can see at a glance where data comes from and where results go.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"              # downloads, never edited by hand
REFERENCE = ROOT / "data" / "reference"  # small hand-written tables (rules, crosswalks)
PROCESSED = ROOT / "data" / "processed"  # everything the pipeline produces

# Each source: a human title, the version we rely on, the URL and the local file name.
SOURCES = {
    "wafct_2019": {
        "title": "FAO/INFOODS Food Composition Table for Western Africa (2019), Excel datasheets",
        "version": "WAFCT 2019",
        "url": "https://www.fao.org/fileadmin/user_upload/faoweb/2020/WAFCT_2019.xlsx",
        "file": "WAFCT_2019.xlsx",
    },
    "wafct_2019_user_guide": {
        "title": "FAO/INFOODS Food Composition Table for Western Africa (2019), User Guide (PDF)",
        "version": "WAFCT 2019",
        "url": "https://www.fao.org/3/ca7779b/CA7779B.PDF",
        "file": "WAFCT_2019_UserGuide.pdf",
    },
    "fdc_foundation": {
        "title": "USDA FoodData Central, Foundation Foods (CSV)",
        "version": "October 2026 release (2026-10-29)",
        "url": "https://fdc.nal.usda.gov/fdc-datasets/FoodData_Central_foundation_food_csv_2026-10-29.zip",
        "file": "FoodData_Central_foundation_food_csv_2026-10-29.zip",
    },
    "fdc_sr_legacy": {
        "title": "USDA FoodData Central, SR Legacy (CSV)",
        "version": "April 2018 release (2018-04), final release of SR",
        "url": "https://fdc.nal.usda.gov/fdc-datasets/FoodData_Central_sr_legacy_food_csv_2018-04.zip",
        "file": "FoodData_Central_sr_legacy_food_csv_2018-04.zip",
    },
    "sr_legacy_ascii": {
        "title": "USDA National Nutrient Database for Standard Reference, Legacy Release, ASCII files",
        "version": "SR Legacy (2018). Used only for NUTR_DEF (USDA's own INFOODS tagnames) "
                   "and FOOD_DES (scientific names), which the FoodData Central CSV does not carry",
        "url": "https://www.ars.usda.gov/ARSUserFiles/80400535/DATA/SR-Legacy/SR-Leg_ASC.zip",
        "file": "SR-Leg_ASC.zip",
    },
}

MANIFEST = RAW / "SOURCES.json"

# The full table (57 components) without the statistics rows.
WAFCT_SHEET = "05 NV_sum_57 (per 100g EP)"
WAFCT_COMPONENT_SHEET = "02 Components"

SOURCE_WAFCT = "WAFCT2019"
SOURCE_SR = "USDA_SR_Legacy_2018-04"
SOURCE_FF = "USDA_Foundation_2026-10"
