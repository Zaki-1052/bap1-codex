# paper/comparisons.py
"""Join archived display records and uncapped peak comparisons for all cells in 1C, 2E and S1F."""
from pathlib import Path
import hashlib
from math import isclose
from zipfile import ZipFile

import numpy as np
import openpyxl as xl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parent / "reviews"
ADULT = REV / "audit_contacts"
EARLY = REV / "paper_supplement"
KEY = ["panel", "query", "target"]
STATS = ["hits", "n", "other_hits", "others", "log2OR", "lo", "hi"]
RENAMES = {"comparison_hits":"other_hits", "comparison_n":"others", "other_n":"others", "QuerySet":"query", "TargetSet":"target"}


def indexed(d, cols):
    return d.rename(columns=RENAMES).set_index(KEY, verify_integrity=True)[cols]


def assemble():
    adult = pd.read_table(REV/"paper_versions/svg_matches.tsv")
    early = pd.read_table(EARLY/"archive.tsv").assign(panel="S1F")
    raw = ["observed","n_query","log2OR","z","padj"]
    archived = pd.concat([indexed(x, raw) for x in [adult,early]]).add_prefix("archived_")
    x = pd.read_table(ADULT/"replacement/estimates.tsv")
    x = indexed(x, STATS)
    y = indexed(pd.read_table(EARLY/"estimates.tsv").assign(panel="S1F"), STATS)
    first = pd.concat([x,y])
    assert len(first)==len(archived)==142 and first.index.equals(first.index.unique())
    assert set(first.index)==set(archived.index)
    full = pd.read_table(HERE/"fullpeaks/effects.tsv")
    primary = indexed(full[full.rule!="finest"], STATS)
    new = first.copy()
    assert len(primary)==96 and primary.index.isin(first.index).all()
    new.loc[primary.index,STATS] = primary
    units = [("Full peak" if k in primary.index else {"DEG":"Gene body", "TAD":"Whole domain",
              "loops":"Distinct anchor"}[k[1].rsplit("_",1)[0]]) for k in new.index]
    z = new.assign(unit=units).join(archived, how="left")
    a,b,c,d = z.hits, z.n-z.hits, z.other_hits, z.others-z.other_hits
    np.testing.assert_allclose(z.log2OR, np.log2((a+.5)*(d+.5)/((c+.5)*(b+.5))), atol=1e-9, rtol=0)
    assert z.notna().all().all()
    z["archived_test"] = ["Placement" if k[0]=="2E" and k in primary.index else "Label" for k in z.index]
    z["archived_unit_for_color"] = np.where(z.archived_test=="Placement","Base pairs","Intervals")
    z["archived_sign_disagrees"] = (z.archived_z*z.archived_log2OR < 0)
    z["selected_fraction"] = z.hits / z.n
    z["other_fraction"] = z.other_hits / z.others
    z["changed_sign"] = (z.archived_log2OR * z.log2OR < 0)
    assert z.archived_test.eq("Placement").sum()==24
    assert z.loc[z.archived_test=="Placement","archived_sign_disagrees"].sum()==7
    f = pd.read_table(ADULT/"loops/associations.tsv")
    genes = f[(f.rule=="finest") & f["query"].str.startswith("DEG_")].assign(panel="2E")
    refined = pd.concat([indexed(full.loc[full.rule=="finest"],STATS), indexed(genes, STATS)])
    assert len(refined)==30 and refined.index.isin(z.index).all()
    w = z.join(refined.add_prefix("finest_")).reset_index()
    columns = KEY+["unit","hits","n","selected_fraction","other_hits","others","other_fraction","log2OR","lo","hi",
                 "archived_observed","archived_n_query","archived_log2OR","archived_unit_for_color","archived_z",
                 "archived_padj","archived_test","archived_sign_disagrees","changed_sign"]+["finest_"+c for c in STATS]
    w = w[columns]
    w.to_csv(HERE/"comparisons.tsv",sep="\t",index=False,float_format="%.12g")
    print("Reference and comparison classifications")
    print(w.groupby(["panel","unit"]).agg(cells=("unit","size"),display_vs_recount=("changed_sign","sum"),
                                        color_vs_z=("archived_sign_disagrees","sum")))
    return w


def check_note(t):
    note = (HERE/"Hi-C-review.md").read_text()
    df = t.set_index(["panel","query","target"])
    for q in ["DEG_down","K27ac_down","K119ub_up"]:
        r = df.loc[("2E",q,"loops_down")]
        cells = [f"{r.finest_hits:,.0f} / {r.finest_n:,.0f}", f"{r.finest_other_hits:,.0f} / {r.finest_others:,.0f}",
                 f"{r.finest_log2OR:+.2f} [{r.finest_lo:.2f}, {r.finest_hi:.2f}]"]
        assert any(all(s in row for s in cells) for row in note.splitlines()), cells
    for panel,q,k,num in [("1C","K119ub_up","A_cmpt",3),("2E","K27ac_up","loops_up",2)]:
        r = df.loc[(panel,q,k)]
        for val in [f"{r.hits:,}/{r.n:,}", f"{r.other_hits:,}/{r.others:,}",
                    f"{r.log2OR:+.{num}f}**" if panel=="1C" else f"{r.log2OR:+.{num}f}",
                    f"[{r.lo:.2f}, {r.hi:.2f}]"]:
            assert val.replace("-","−") in note,val
    print("Verified counts and intervals for the five examples in the note.")


def workbook(tbl):
    book = xl.Workbook()
    about = book.active
    about.title = "How to read"
    about.sheet_view.showGridLines = False
    about.column_dimensions["A"].width = 27
    about.column_dimensions["B"].width = 98
    lines = [
        ("FERGUSON LAB", "Bap1 Hi-C  /  Reference exports and full-width comparisons"),
        ("Scope", "The 68, 42 and 32 rows correspond to the December server plots. The final local layout may differ. "
         "Check the version by the query and target names and by the archived counts."),
        ("Direction", "Up or down refers to Bap1 mutant versus control. DEG denotes a gene-body RNA comparison. "
         "PC1 up and down are signed changes, which need not cross zero. A and B use control PC1."),
        ("New estimate", "Each selected unit counts once if it touches any target. Compare with all other tested units "
         "of that assay, including the opposite direction. Peak rows use uncapped paper intervals and the bin-first mask."),
        ("Uncertainty", "Log₂ odds ratios add 0.5 to all four cells. Limits are the central 95% of 10,000 whole-autosome "
         "resamples conditional on the measured samples. These are descriptive comparisons."),
        ("1C", "Adult peaks and genes against domains and compartments, plus whole TADs against compartments. "
         "The December chromosome correction is present. Some peak groups do not belong to the stated label universe."),
        ("2E", "RNA and chromatin against adult anchors. For compartment rows the original display is transposed. "
         "Here query and target always reflect the calculation. Anchor labels can overlap."),
        ("S1F", "P12 molecular measurements, P13 compartments. Control A and B overlap frequencies are sensitive to masking order."),
        ("Archived columns", "These fields identify the version and retain the original tests for review only. "
         "In 24 placement cells color summarizes bases and z tests peaks. A difference in signs can reflect different questions."),
        ("Two sign flags", "Color vs z refers to two archived values. Color vs revised refers to the archived color and "
         "the tested-unit comparison. Neither flag is a significance test."),
        ("Finest columns", "A separate check of 30 cells using the finest coordinate per candidate group. Empty cells "
         "indicate that the check does not apply here. Earlier columns retain the paper's loop selection."),
        ("Placement sheet", "The archived placement test and legal placements use the original capped geometry. "
         "Counts on one common set of contained peaks isolate the consequence of changing only the placement rule."),
        ("Sources", "See Hi-C-review.pdf and paper/README.md. Methods, raw counts, scripts and all version checks are held in the local research record.")
    ]
    for i,(label,body) in enumerate(lines,1):
        about.append([label,body])
        about.row_dimensions[i].height = 36 if i==1 else 54
        for cell in about[i]:
            cell.alignment=Alignment(wrap_text=True, vertical="center",indent=1)
            cell.fill=PatternFill("solid",fgColor="14364D" if i==1 else "F0F6F6" if i%2==0 else "FFFFFF")
            cell.font=Font(name="Calibri",size=12 if i==1 else 11,bold=i==1 or cell.column==1,
                           color="FFFFFF" if i==1 else "00665E" if cell.column==1 else "163547")
    about.freeze_panes="B2"
    heads = ["Panel","Query","Target","Unit","Hits","Selected n","Selected %","Other hits","Other n","Other %",
             "Log₂ OR","Low","High","Old hits","Old n","Old color log₂ OR","Color unit","Old z","Old adj. P",
             "Old test","Color vs z sign differs","Color vs revised sign differs","Finest hits","Finest n",
             "Finest other hits","Finest other n","Finest log₂ OR","Finest low","Finest high"]
    assert len(heads)==len(tbl.columns)
    inputs = []
    for name in ["1C","2E","S1F"]:
        x=tbl[tbl.panel==name]
        if name!="2E":
            x=x.iloc[:,:22]
        inputs.append((name,x,heads[:len(x.columns)]))
    a=pd.read_table(REV/"paper_null_critique/same_support.tsv")
    inputs.append(("Placement",a,list(a.columns)))
    for name,x,header in inputs:
        sheet=book.create_sheet(name)
        sheet.append(header)
        for row in x.itertuples(index=False,name=None):
            sheet.append([None if pd.isna(v) else v for v in row])
        sheet.auto_filter.ref=sheet.dimensions
        sheet.freeze_panes="C2" if name=="Placement" else "D2"
        sheet.row_dimensions[1].height=43
        sheet.sheet_view.showGridLines=False
        for col,head in enumerate(header,1):
            letter=get_column_letter(col)
            sheet.column_dimensions[letter].width = (max(20,len(head)+4) if name=="Placement" else
                         19 if col in [2,3,4,16,17,21,22] else 13.5)
            cell=sheet.cell(1,col)
            cell.font=Font(name="Calibri",bold=True,size=10,color="FFFFFF")
            cell.fill=PatternFill("solid",fgColor="16354D" if col<14 else "754F22" if col<=22 else "00665E")
            cell.alignment=Alignment(wrap_text=True,vertical="center",indent=1)
        for i,row in enumerate(sheet.iter_rows(min_row=2),2):
            for c in row:
                c.font=Font(name="Calibri",size=10,color="14364D")
                c.fill=PatternFill("solid",fgColor="E9F3F3" if i%2==0 else "FFFFFF")
                if name!="Placement" and c.column in [21,22] and c.value:
                    c.fill=PatternFill("solid",fgColor="FFE1B3")
                if isinstance(c.value,float):
                    if name!="Placement" and c.column in [7,10]:c.number_format="0.00%"
                    elif name!="Placement" and c.column==19:c.number_format="0.000E+00"
                    elif c.value.is_integer():c.number_format="#,##0"
                    else:c.number_format="0.000"
    output=HERE/"Hi-C-comparisons.xlsx"
    book.save(output)
    with ZipFile(output) as archive:
        assert archive.testzip() is None and not any("externalLinks" in f for f in archive.namelist())
    result=xl.load_workbook(output,read_only=True)
    for name,x,header in inputs:
        data=result[name].iter_rows(values_only=True)
        assert list(next(data))==header
        for orig,row in zip(x.itertuples(index=False,name=None),data,strict=True):
            for a,b in zip(orig,row,strict=True):
                if pd.isna(a): assert b is None
                elif isinstance(a,float): assert isclose(a,b,rel_tol=2e-14,abs_tol=1e-13)
                else: assert a==b
    result.close()
    print("Verified all workbook entries",hashlib.sha256(output.read_bytes()).hexdigest())


if __name__=="__main__":
    frame=assemble()
    check_note(frame)
    workbook(frame)
