def parse_vcf(file, max_variants=None):
    """
    Robust VCF parser for real-world files.

    Returns every variant by default. Pass max_variants to cap the list
    (e.g. the public Streamlit demo, where each variant costs a VEP call);
    callers that cap should tell the user how many were dropped.
    """

    variants = []

    for line in file:

        # Convert bytes → string
        if isinstance(line, bytes):
            line = line.decode("utf-8")

        # Skip headers
        if line.startswith("#"):
            continue

        line = line.strip()

        if not line:
            continue

        # Split columns
        parts = line.split("\t") if "\t" in line else line.split()

        if len(parts) < 5:
            continue

        try:
            chrom = parts[0].replace("chr", "")
            pos   = int(parts[1])   # ✅ fixed
            variant_id = parts[2] if len(parts) >= 3 else "."
            ref   = parts[3]
            alt_field = parts[4]
            # Genotype: FORMAT is parts[8], first sample's GT is parts[9]
            # (only present in multi-column VCFs with sample data)
            genotype = "0/1"  # default assumption: heterozygous
            if len(parts) >= 10:
                fmt_fields = parts[8].split(":")
                sample_fields = parts[9].split(":")
                if "GT" in fmt_fields:
                    gt_idx = fmt_fields.index("GT")
                    if gt_idx < len(sample_fields):
                        genotype = sample_fields[gt_idx]

            # Handle multiple ALT alleles
            alt_list = alt_field.split(",")

            # INFO field
            info = parts[7] if len(parts) >= 8 else ""

            gene = "Unknown"
            info_fields = {}
            for kv in info.split(";"):
                if "=" in kv:
                    k, _, v = kv.partition("=")
                    info_fields[k] = v

            # Try extracting gene from common formats
            if "GENE=" in info:
                gene = info.split("GENE=")[1].split(";")[0]

            elif "ANN=" in info:
                # SnpEff format
                gene = info.split("ANN=")[1].split("|")[3]

            elif "CSQ=" in info:
                # VEP format (simplified)
                gene = info.split("CSQ=")[1].split("|")[3]

            # Create one entry per ALT allele
            for alt in alt_list:

                if alt in [".", "*", ""]:
                    continue

                variants.append({
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "gene": gene,
                    "id": variant_id,
                    "genotype": genotype,
                    "info_fields": info_fields
                })

        except Exception:
            continue  # skip bad lines safely

    if max_variants is not None:
        return variants[:max_variants]
    return variants
