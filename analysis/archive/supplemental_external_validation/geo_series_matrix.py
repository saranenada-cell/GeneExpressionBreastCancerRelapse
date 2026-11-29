
from pathlib import Path
from io import StringIO
import csv
import pandas as pd


def _read_lines(file_path):
    """Read a GEO Series Matrix text file."""
    with open(file_path, "r", encoding="utf-8-sig") as file:
        return file.readlines()


def load_expression_matrix(file_path):
    """
    Extract the expression matrix between
    !series_matrix_table_begin and !series_matrix_table_end.

    Returns:
        DataFrame with ID_REF as index and samples as columns.
    """

    lines = _read_lines(file_path)

    start = next(
        (i for i, line in enumerate(lines)
         if line.strip() == "!series_matrix_table_begin"),
        None
    )

    end = next(
        (i for i, line in enumerate(lines)
         if line.strip() == "!series_matrix_table_end"),
        None
    )

    if start is None or end is None:
        raise ValueError("Could not locate expression matrix markers.")

    if end <= start + 1:
        raise ValueError("Expression matrix section is empty or invalid.")

    matrix_text = "".join(lines[start + 1:end])

    expression = pd.read_csv(
        StringIO(matrix_text),
        sep="\t",
        index_col=0,
        low_memory=False
    )

    expression.index.name = "ID_REF"

    return expression



def load_sample_metadata(file_path):
    """
    Extract GEO sample metadata and clinical characteristics.

    Parses each sample's characteristic name individually,
    rather than assuming all samples in a row have the same name.
    """

    lines = _read_lines(file_path)
    sample_records = {}

    for line in lines:
        if not line.startswith("!Sample_"):
            continue

        fields = next(csv.reader([line], delimiter="\t"))
        field_name = fields[0].replace("!Sample_", "")
        values = fields[1:]

        sample_records.setdefault(field_name, []).append(values)

    if "geo_accession" not in sample_records:
        raise ValueError("Could not find !Sample_geo_accession.")

    sample_ids = sample_records["geo_accession"][0]

    metadata = pd.DataFrame(index=sample_ids)
    metadata.index.name = "Sample_ID"

    # Extract standard sample metadata
    for field_name, records in sample_records.items():

        if field_name == "characteristics_ch1":
            continue

        values = records[0]
        metadata[field_name] = pd.Series(
            values,
            index=sample_ids
        )

    # Parse characteristics individually for each sample
    characteristics = sample_records.get("characteristics_ch1", [])

    for record in characteristics:

        for sample_id, value in zip(sample_ids, record):

            if ":" not in value:
                continue

            name, val = value.split(":", 1)

            name = name.strip()
            val = val.strip()

            if name not in metadata.columns:
                metadata[name] = pd.NA

            metadata.at[sample_id, name] = val

    return metadata



def match_samples(expression, metadata):
    """
    Match expression columns to metadata sample IDs.

    Returns:
        expression_matched, metadata_matched
    """

    common_samples = [
        sample for sample in expression.columns
        if sample in metadata.index
    ]

    expression_matched = expression[common_samples].copy()
    metadata_matched = metadata.loc[common_samples].copy()

    print("Expression samples:", expression.shape[1])
    print("Metadata samples:", len(metadata))
    print("Matched samples:", len(common_samples))
    print("Unmatched expression samples:",
          expression.shape[1] - len(common_samples))
    print("Unmatched metadata samples:",
          len(metadata) - len(common_samples))

    return expression_matched, metadata_matched


def standardize_clinical_metadata(
    metadata,
    column_map,
    value_maps=None,
    followup_to_months=1
):
    """
    Standardize clinical metadata across GEO datasets.
    """

    import pandas as pd

    if value_maps is None:
        value_maps = {}

    required_columns = [
        "Relapse",
        "ER_status",
        "Follow_up_months",
        "Lymph_node_status"
    ]

    clinical = pd.DataFrame(index=metadata.index)

    for column in required_columns:

        source_column = column_map.get(column)

        if source_column is None:
            clinical[column] = pd.NA
            continue

        if source_column not in metadata.columns:
            clinical[column] = pd.NA
            print(f"WARNING: Source column not found: {source_column}")
            continue

        values = metadata[source_column].copy()

        if column == "Follow_up_months":

            clinical[column] = (
                pd.to_numeric(values, errors="coerce")
                * followup_to_months
            )

        elif column in value_maps:

            normalized = (
                values.astype("string")
                .str.strip()
                .str.lower()
            )

            normalized = normalized.replace({
                "": pd.NA,
                "na": pd.NA,
                "nan": pd.NA,
                "--": pd.NA,
                "unknown": pd.NA
            })

            mapping = {
                str(key).strip().lower(): value
                for key, value in value_maps[column].items()
            }

            clinical[column] = normalized.map(mapping)

        else:
            clinical[column] = values

    clinical["Relapse"] = pd.to_numeric(
        clinical["Relapse"], errors="coerce"
    ).astype("Int64")

    return clinical



def review_clinical_metadata(metadata):
    """
    Review GEO clinical metadata before standardizing it.
    Displays available columns, missing values, and sample values.
    """

    print("Metadata shape:", metadata.shape)

    print("\nAvailable columns:")
    for column in metadata.columns:
        print(f"- {column}")

    print("\nMissing values by column:")
    print(metadata.isna().sum().sort_values(ascending=False))

    print("\nUnique values by column:")
    for column in metadata.columns:
        print(f"\n{column}:")
        print(metadata[column].value_counts(dropna=False).head(15))

    return metadata.head()
