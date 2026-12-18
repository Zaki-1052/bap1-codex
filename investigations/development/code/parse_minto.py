# investigations/development/code/parse_minto.py
"""Preserve the tabular public data with their exact source headers for analysis."""
from minto_download import *

def main():
    for k in [2,4,5]:
        book=openpyxl.load_workbook(file(k),read_only=True,data_only=True)
        for i,sheet in enumerate(book.worksheets):
            it=sheet.values
            fields=list(next(it))
            print(k,i,sheet.title,sheet.max_row,fields,flush=True)
            d=pd.DataFrame(it,columns=fields)
            d=d.dropna(how="all")
            print(d.shape,"unique",d.nunique().tolist(),"empty",d.isna().sum().tolist(),flush=True)
            if k==2 and i==0:
                print(d["Label"].value_counts().to_dict())
                print(d.groupby("Label")[["Avg Norm Reads (Early)","Avg Norm Reads (Late)"]].median())
            if sheet.title=="Data Dictionary":
                print(d.to_string(index=False)[:1000])
                continue
            d.to_csv(LARGE/f"minto_{k}_{i}.tsv.gz",sep="\t",index=False,na_rep="NA")
            print("Saved",k,i,flush=True)
    print("finished")

if __name__=="__main__":
    main()
