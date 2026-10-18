#!/usr/bin/env python3
import os

import csv
from pathlib import Path
import xlsxwriter


BASE = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))

SHEETS = [
    (
        "Master_60",
        BASE / "results/master_esmfold_boltz2_60_with_accuracy.csv",
    ),
    (
        "ESMFold_raw",
        BASE / "results/all60_esmfold/all60_esmfold_stats.csv",
    ),
    (
        "Boltz2_raw",
        BASE / "results/all60_boltz2_cpu/all60_boltz2_cpu_stats.csv",
    ),
    (
        "ESMFold_USalign",
        BASE / "results/esmfold_frozen40_usalign/esmfold_frozen40_usalign_results.csv",
    ),
    (
        "Boltz2_USalign",
        BASE / "results/boltz2_cpu_frozen40_usalign/boltz2_cpu_frozen40_usalign_results.csv",
    ),
    (
        "Reference_manifest",
        BASE / "reference_data/frozen_experimental_reference_manifest_40.csv",
    ),
]

OUTPUT = BASE / "results/esmfold_boltz2_analysis.xlsx"


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.reader(handle))


def convert_value(value):
    value = value.strip()

    if value == "":
        return ""

    try:
        if "." not in value and "e" not in value.lower():
            return int(value)

        return float(value)

    except ValueError:
        return value


def main():
    workbook = xlsxwriter.Workbook(str(OUTPUT))

    header_format = workbook.add_format(
        {
            "bold": True,
            "border": 1,
            "text_wrap": True,
        }
    )

    text_format = workbook.add_format(
        {
            "border": 1,
        }
    )

    number_format = workbook.add_format(
        {
            "border": 1,
            "num_format": "0.0000",
        }
    )

    integer_format = workbook.add_format(
        {
            "border": 1,
            "num_format": "0",
        }
    )

    for sheet_name, path in SHEETS:
        if not path.exists():
            raise FileNotFoundError(path)

        rows = read_csv(path)

        worksheet = workbook.add_worksheet(sheet_name)
        worksheet.freeze_panes(1, 1)

        headers = rows[0]
        data = rows[1:]

        for column, header in enumerate(headers):
            worksheet.write(
                0,
                column,
                header,
                header_format,
            )

        for row_number, row in enumerate(data, start=1):
            for column, raw_value in enumerate(row):
                value = convert_value(raw_value)

                if isinstance(value, int):
                    worksheet.write_number(
                        row_number,
                        column,
                        value,
                        integer_format,
                    )

                elif isinstance(value, float):
                    worksheet.write_number(
                        row_number,
                        column,
                        value,
                        number_format,
                    )

                else:
                    worksheet.write(
                        row_number,
                        column,
                        value,
                        text_format,
                    )

        worksheet.autofilter(
            0,
            0,
            len(data),
            len(headers) - 1,
        )

        for column, header in enumerate(headers):
            width = 15

            if "protein_id" in header:
                width = 32

            elif any(
                word in header.lower()
                for word in [
                    "file",
                    "path",
                    "structure",
                    "notes",
                    "reason",
                    "error",
                ]
            ):
                width = 40

            worksheet.set_column(
                column,
                column,
                width,
            )

    workbook.close()

    print("Wrote:", OUTPUT)


if __name__ == "__main__":
    main()
