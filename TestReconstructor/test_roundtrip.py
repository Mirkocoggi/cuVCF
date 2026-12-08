"""Round trip check: VCF -> cuVCF -> reconstructed VCF, compared field by field.

TestReconstructor/roundtrip_cases.vcf is written by hand, so it is the expected output too.
The comparison is on values, not on text. These differences are accepted:
  - order of the INFO keys and of the FORMAT keys;
  - float text and fp16 rounding (1e-3 relative tolerance);
  - a missing field written as "." or left out (the VCF spec allows both).

Number=R fields (INFO and FORMAT, Integer, Float and String) are checked in the output and in the
tables: REF value in DF1 / DF3, ALT values in DF2 / DF4. AD is checked declared Number=R and, in a
copy, Number=. as in older files: AD is always handled as Number=R.

Run from the repo root, after a CMake build into build/:
    PYTHONPATH=build python TestReconstructor/test_roundtrip.py
"""
import importlib
import os
import re
import sys
import tempfile

CASES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "roundtrip_cases.vcf")


def read_vcf(path):
    """Return ({"INFO": {id: type}, "FORMAT": {id: type}}, header lines, records)."""
    types = {"INFO": {}, "FORMAT": {}}
    header, records = [], []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                header.append(line)
                m = re.match(r"##(INFO|FORMAT)=<ID=([^,]+),.*Type=(\w+)", line)
                if m:
                    types[m.group(1)][m.group(2)] = m.group(3)
            else:
                records.append(line.split("\t"))
    return types, header, records


def number(text, kind):
    if text == ".":
        return None
    return float(text) if kind == "Float" else text


def values(text, kind):
    """Split a field: all-missing arrays count as a missing field."""
    vals = [number(v, kind) for v in text.split(",")]
    return None if all(v is None for v in vals) else vals


def parse_info(text, types):
    fields = {}
    if text == ".":
        return fields
    for item in text.split(";"):
        key, _, val = item.partition("=")
        parsed = True if not val else values(val, types.get(key, "String"))
        if parsed is not None:
            fields[key] = parsed
    return fields


def parse_cell(keys, cell, types):
    fields = {}
    for key, val in zip(keys, cell.split(":")):
        parsed = val if key == "GT" else values(val, types.get(key, "String"))
        if parsed is not None:
            fields[key] = parsed
    return fields


def same(a, b):
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, float) and isinstance(b, float):
        return abs(a - b) <= 1e-3 * max(abs(a), 1.0)
    return a == b


def compare_fields(where, expected, got, errors):
    for key in sorted(set(expected) | set(got)):
        if key not in got:
            errors.append(f"{where} {key}: expected {expected[key]}, missing in the output")
        elif key not in expected:
            errors.append(f"{where} {key}: not in the input, got {got[key]}")
        elif not same(expected[key], got[key]):
            errors.append(f"{where} {key}: expected {expected[key]}, got {got[key]}")


def compare(out_path, expected_path=CASES):
    types, header_in, rows_in = read_vcf(expected_path)
    _, header_out, rows_out = read_vcf(out_path)
    errors = []
    if header_in != header_out:
        errors.append("header differs")
    if len(rows_in) != len(rows_out):
        return errors + [f"expected {len(rows_in)} records, got {len(rows_out)}"]

    for exp, got in zip(rows_in, rows_out):
        where = f"{exp[0]}:{exp[1]}"
        for col, name in ((0, "CHROM"), (1, "POS"), (2, "ID"), (3, "REF"), (4, "ALT"), (6, "FILTER")):
            if exp[col] != got[col]:
                errors.append(f"{where} {name}: expected {exp[col]}, got {got[col]}")
        if not same(number(exp[5], "Float"), number(got[5], "Float")):
            errors.append(f"{where} QUAL: expected {exp[5]}, got {got[5]}")
        compare_fields(f"{where} INFO", parse_info(exp[7], types["INFO"]),
                       parse_info(got[7], types["INFO"]), errors)
        if len(exp) != len(got):
            errors.append(f"{where}: expected {len(exp)} columns, got {len(got)}")
            continue
        for s in range(9, len(exp)):
            compare_fields(f"{where} S{s - 8}",
                           parse_cell(exp[8].split(":"), exp[s], types["FORMAT"]),
                           parse_cell(got[8].split(":"), got[s], types["FORMAT"]), errors)
    return errors


def number_dot_copy(tmp):
    """The same cases with AD declared Number=. as in older files: AD is always handled as Number=R."""
    path = os.path.join(tmp, "cases_ad_number_dot.vcf")
    with open(CASES) as src, open(path, "w") as dst:
        for line in src:
            if line.startswith("##FORMAT=<ID=AD,"):
                line = line.replace("Number=R", "Number=.")
            dst.write(line)
    return path


def check_r_columns(module, res, cases):
    """A Number=R field: the REF value in DF1 (INFO) or DF3 (FORMAT), the ALT values in DF2 / DF4."""
    records = [l.split("\t") for l in open(cases) if not l.startswith("#")]
    var = next(i for i, r in enumerate(records) if r[1] == "800")   # RD=10,5   S1 AD 3,4   S2 AD 0,9
    errors = []
    as_int = lambda x: x[0] if isinstance(x, (bytes, bytearray)) else int(x)  # alt_id is a char column

    df1 = module.get_var_columns_data(res.var_columns)
    df2 = module.get_alt_columns_data(res.alt_columns)
    if df1["RD"][var] != 10:
        errors.append(f"INFO RD of chr2:800: DF1 (REF value) is {df1['RD'][var]}, expected 10")
    alts = [int(v) for vid, v in zip(df2["var_id"], df2["RD"]) if int(vid) == var]
    if alts != [5]:
        errors.append(f"INFO RD of chr2:800: DF2 (ALT values) are {alts}, expected [5]")

    df3 = module.get_sample_columns_data(res.samp_columns)
    df4 = module.get_alt_format_data(res.alt_sample)
    n_samples = 2
    refs = [df3["AD"][var * n_samples + s] for s in range(n_samples)]
    if refs != [3, 0]:
        errors.append(f"FORMAT AD of chr2:800: DF3 (REF values) are {refs}, expected [3, 0]")
    rows = [(int(s), as_int(a), int(v)) for vid, s, a, v in zip(df4["var_id"], df4["samp_id"], df4["alt_id"], df4["AD"]) if int(vid) == var]
    if rows != [(0, 0, 4), (1, 0, 9)]:
        errors.append(f"FORMAT AD of chr2:800: DF4 (sample, alt_id, ALT value) rows are {rows}, expected [(0, 0, 4), (1, 0, 9)]")
    return errors


def check_backend(name):
    try:
        module = importlib.import_module(name)
    except ImportError as e:
        print(f"{name}: skipped ({e})")
        return 0

    with tempfile.TemporaryDirectory() as tmp:
        out_path = os.path.join(tmp, "out.vcf")
        errors = []
        # AD is declared Number=R in roundtrip_cases.vcf and Number=. in the copy
        for cases in (CASES, number_dot_copy(tmp)):
            label = os.path.basename(cases)
            res = module.vcf_parsed()
            res.run(cases, 4)
            res.reconstruct_vcf(out_path, 4)
            errors += [f"{label}: {e}" for e in compare(out_path, cases) + check_r_columns(module, res, cases)]

        try:
            res.reconstruct_vcf(os.path.join(tmp, "missing_dir", "out.vcf"), 4)
            errors.append("unwritable path: no error raised")
        except RuntimeError:
            pass

        if os.path.exists("/dev/full"):  # Linux: every write fails with "no space left"
            try:
                res.reconstruct_vcf("/dev/full", 4)
                errors.append("disk full (/dev/full): no error raised")
            except RuntimeError:
                pass

    for e in errors:
        print(f"  {name} FAIL {e}")
    print(f"{name}: {'OK' if not errors else str(len(errors)) + ' errors'}")
    return len(errors)


def main():
    total = sum(check_backend(name) for name in ("CPUParser", "GPUParser"))
    sys.exit(1 if total else 0)


if __name__ == "__main__":
    main()
