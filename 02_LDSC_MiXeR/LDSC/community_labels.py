import re
from pathlib import Path
BOOK = Path("Supplementary_Tables.xlsx")
LABELS = {
    "Alcohol-related disorders": "Alcohol drinking (proxy for Alcohol-related disorders)",
    "Alcoholism": "Alcohol drinking (proxy for Alcohol-related disorders)",
    "BMI": "BMI (proxy for Obesity)",
    "Back pain": "backpain",
    "Bipolar": "Bipolar disorder",
    "Chronic airway obstruction": "FEV1 (proxy for Chronic airway obstruction)",
    "Constipation": "Stool frequency (proxy for Constipation)",
    "Mental status": "Altered mental status",
    "Symptoms mulitple systems": "Symptoms involving nervous and musculoskeletal systems",
    "Tobacco use disorder": "Cigarettes per day (proxy for Tobacco use disorder)",
}

COMMUNITY_NAMES = {
    "C1": "Gut-brain axis",
    "C2": "Uremic-brain axis",
    "C3": "Affective-addictive",
    "C4": "Cardiometabolic-respiratory",
}

COMMUNITIES = {
    "C1": [
        "backpain", "GERD", "Abdominal pain", "Vomitting",
        "Stool frequency (proxy for Constipation)", "Headache", "Fibromyalgia",
        "Spondylosis", "Irritable Bowel Syndrome",
    ],
    "C2": [
        "Symptoms involving nervous and musculoskeletal systems",
        "Urinary tract infection", "Anemia", "Hypovolemia", "Urinary incontinence",
        "Altered mental status", "Acute renal failure",
    ],
    "C3": [
        "Anxiety disorder", "Cigarettes per day (proxy for Tobacco use disorder)",
        "Bipolar disorder", "Alcohol drinking (proxy for Alcohol-related disorders)",
    ],
    "C4": [
        "BMI (proxy for Obesity)", "Osteoarthrosis", "Chest pain", "Sleep apnea",
        "FEV1 (proxy for Chronic airway obstruction)", "Asthma",
        "Essential hypertension", "Hyperlipidemia", "Type 2 diabetes",
    ],
}
COMMUNITY = {trait: group for group, traits in COMMUNITIES.items() for trait in traits}


def normalize(value):
    value = re.sub(r"[^ -~]", " ", str(value))
    value = re.sub(r"\s+", " ", value).strip()
    return LABELS.get(value, value)


