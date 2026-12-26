from pathlib import Path
import csv, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
rows=list(csv.DictReader(open("results/summary.csv")))
def value(code,frame,error):
    return int(next(r["logical_failures"] for r in rows if (r["code"],r["frame"],r["error_set"])==(code,frame,error)))
fig,ax=plt.subplots(figsize=(8,4.6))
labels=["5-qubit\ngeneral (106)","6-qubit\nE1 (79)","6-qubit\ngeneral (154)"]
vals=[value("perfect5","IIIII","all_weight_le_2"),value("adapted6","IIIIII","E1"),value("adapted6","IIIIII","all_weight_le_2")]
bars=ax.bar(labels,vals,color=["#64748b","#168276","#b45309"],width=.6)
ax.bar_label(bars,padding=5);ax.set_ylim(0,9);ax.set_ylabel("Undetected distinct Pauli operators")
ax.set_title("Exact detection checks: model-specific vs general errors",loc="left",fontweight="bold",fontsize=12)
ax.text(0,-.25,"Counts, not probabilities; code sizes and error sets differ. Identity included in denominators.",transform=ax.transAxes,fontsize=9)
ax.spines[["top","right"]].set_visible(False);fig.subplots_adjust(bottom=.26,left=.13,right=.97,top=.89)
fig.savefig("results/primary_detection.png",dpi=180)
plt.close(fig)
