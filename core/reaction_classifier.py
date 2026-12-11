def classify_groups(fg_reactants, fg_products, reactants=()):
    """Map detected functional groups to a mechanism name. No RDKit required."""
    fg_reactants = set(fg_reactants)
    fg_products = set(fg_products)
    raw = " ".join(str(item) for item in reactants)
    lowered = raw.lower()
    water = "H2O" in raw or "h2o" in lowered or "water" in lowered

    if "alkyl halide" in fg_reactants and "alkene" in fg_products:
        return "E2 Elimination Reaction"
    if "alkyl halide" in fg_reactants and "alcohol" in fg_products:
        return "SN1 Substitution Reaction" if water else "SN2 Substitution Reaction"
    if "amide" in fg_reactants and "amine" in fg_products:
        return "Hoffmann Rearrangement"
    if "amine" in fg_reactants and "amide" in fg_products:
        return "Acylation Reaction"
    if "alcohol" in fg_reactants and "alkene" in fg_products:
        return "E1 Dehydration"
    if "alkyl halide" in fg_reactants and "ether" in fg_products:
        return "Williamson Ether Synthesis"
    return "Unknown Organic Reaction (rule-based fallback)"


def classify_reaction(reactants, products):
    from core.functional_groups import detect_functional_groups

    try:
        all_smiles = " + ".join(reactants) + " -> " + " + ".join(products)
        print(f"[DEBUG] Classifying Reaction: {all_smiles}")

        fg_reactants = []
        for smi in reactants:
            fg_reactants += detect_functional_groups(smi)

        fg_products = []
        for smi in products:
            fg_products += detect_functional_groups(smi)

        print(f"[DEBUG] FG Reactants: {set(fg_reactants)}")
        print(f"[DEBUG] FG Products: {set(fg_products)}")
        return classify_groups(fg_reactants, fg_products, reactants)
    except Exception as e:
        print(f"[ERROR] classify_reaction failed: {e}")
        return "Unknown (error)"
