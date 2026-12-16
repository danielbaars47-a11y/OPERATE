"""Run from OPERATE after thresholds.R. Aggregate inputs only."""
from pathlib import Path
import os, csv, math, zipfile, hashlib
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import simpleSplit
from pypdf import PdfReader
os.umask(0o077)
out=Path('.') if Path('s5_counts.csv').exists() else Path('outputs/SEH_560_beoordeeld_20261215/models')
read=lambda file:list(csv.DictReader((out/(file.removesuffix('.csv')+'.csv')).open(encoding='utf-8')))
F=out/'OPERATE_SEH_thresholds.pdf'
pdf=canvas.Canvas(str(F),pagesize=A4)
pdf.setTitle("OPERATE | Emergency department risk thresholds")
pdf.setAuthor("OPERATE statistical planning")
for k,ft in [('A','Arial'),('B','Arial Bold')]:pdfmetrics.registerFont(TTFont(k,'/System/Library/Fonts/Supplemental/'+ft+'.ttf'))
navy='#16354A'; teal='#00675D'; grey='#435F71';wash='#E4F3EF';pale='#F0F5F7'
H=A4[1]
def tx(x,t,s,n=9,ft='A',col=navy,rt=False,maxw=529):
 s=str(s)
 assert pdfmetrics.stringWidth(s,ft,n)<=maxw,(s,maxw)
 pdf.setFillColor(HexColor(col));pdf.setFont(ft,n)
 (pdf.drawRightString if rt else pdf.drawString)(x,H-t,s)
def area(y,h,col):pdf.setFillColor(HexColor(col));pdf.rect(33,H-y-h,529,h,fill=1,stroke=0)
def para(t,s,n=9.6,h=13):
 for j,l in enumerate(simpleSplit(s,'A',n,527)):tx(33,t+j*h,l,n,'A',grey)
 return t+(j+1)*h
def sub(y,s):tx(33,y,s,11.7,'B',teal)
def table(y,w,head,body,h=19,highlight=None):
 assert sum(w)==529
 for i,r in enumerate([head]+body):
  area(y,h,navy if not i else wash if i==highlight else pale if i%2 else '#FFFFFF')
  x=33
  for j,(v,sz) in enumerate(zip(r,w)):
   tx(x+6 if not j else x+sz-6,y+h/2+3,v,8.9,'B' if not i or j==0 else 'A','#FFFFFF' if not i else navy,bool(j),sz-11)
   x+=sz
  y+=h
 area(y,.6,'#BED5DB')
def start(i,title):
 tx(33,34,"OPERATE    /    SEH    +    16 DECEMBER 2026",9,'B',teal)
 tx(562,34,"RISK THRESHOLDS    /    STEP 5",9,'B',teal,True)
 area(44,1,'#BED5DB')
 tx(33,76,title,19,'B')
 area(795,1,'#BED5DB')
 tx(33,814,"OPERATE  •  Research use only  •  Internal validation",8.5,'A',grey)
 tx(562,814,f'{i} / 3',9,'B',teal,True)
def link(y,title,url):
 tx(33,y,title,9,'B',teal)
 pdf.linkURL(url,(33,H-y-3,33+pdfmetrics.stringWidth(title,'B',9),H-y+9),relative=0)
keys=[('common','4A'),('common','4C'),('available','4A')]
metrics=['sensitivity','specificity','PPV','NPV']
def pct(x):return f'{100*float(x):.1f}%'
def rates(i,method='OOB_mean'):
 return [r for r in read('s5_counts') if (r['sample'],r['model'])==keys[i] and r['method']==method]
def panel(y,i):
 rows=rates(i)
 assert len(rows)==8 and rows[1]['threshold']=='0.05'
 body=[[f"{100*float(r['threshold']):g}%"]+[r[k] for k in ('flagged','FP','FN')]+[pct(r[k]) for k in metrics] for r in rows]
 table(y,[57,65,57,57,81,81,65,66],['Cutoff','Flagged','FP','Missed','Sensitivity','Specificity','PPV','NPV'],body,19,2)
assert [int(rates(i)[1]['FN']) for i in range(3)]==[3,4,4]
start(1,"Which cutoff should we test for biliary assessment?")
area(94,77,wash)
tx(44,115,"Take 4A at a predicted risk of 5% or higher to prospective validation.",11.4,'B',teal)
tx(44,135,"This proposal prioritises finding cases. In the matched sample, 4A flagged 323 of 432 patients",9.9)
tx(44,150,"and missed 3 of 67 cases. A 10% cutoff flagged 150 fewer people and missed 12 more cases.",9.9)
para(196,"The outcome was confirmed symptomatic gallstone disease explaining abdominal pain at the first emergency presentation after bariatric surgery. The comparison includes the same 67 cases and 365 controls in each model. Counts use one mean out-of-bag risk per patient from the saved 1,000 bootstrap fits.",9.6)
sub(256,"4A   /   Age, RUQ tenderness, total bilirubin and ALT")
panel(271,0)
sub(473,"4C   /   Reported RUQ pain, RUQ tenderness, total bilirubin and ALT")
panel(488,1)
para(682,"RUQ means right upper quadrant. Tenderness is elicited on examination. Flagged patients have a risk at or above the cutoff. FP counts controls flagged for further assessment. Missed counts gallstone cases below the cutoff. PPV and NPV are the positive and negative predictive values.",9.3)
para(743,"At 2.5%, 4C left only seven people below the cutoff. Its 100% NPV in those seven cannot establish safety. No cutoff in this report rules out an internal hernia or supports discharge.",9.5)
pdf.showPage()
start(2,"What would a 5% threshold mean for 4A?")
para(103,"The full cohort includes 560 patients and 81 cases. Model 4A had all required inputs in 463 patients (82.7%), including 71 cases. This page uses the separate 4A fit in those 463 patients. Use page 1 to compare the models directly.",9.7)
sub(167,"4A   /   All 463 patients with recorded inputs")
panel(182,2)
sub(388,"At 5%, the model would flag 325 patients and leave 138 below the cutoff")
table(405,[197,96,116,120],['Out-of-bag classification','Cases','Controls','Total'],[
 ['At or above 5%','67','258','325'],['Below 5%','4','134','138'],['Inputs unavailable','10','87','97'],['All first presentations','81','479','560']],20,2)
para(527,"The 4 missed cases represent 5.6% of the 71 scorable cases. Among the 138 patients below 5%, 4 (2.9%) had gallstone disease. The 97 patients without a score include 10 further cases. They need a separate clinical assessment pathway and are excluded from all threshold metrics.",9.7)
sub(603,"How much additional assessment is involved?")
para(626,"At 10%, 4A would flag 173 people and miss 16 cases. Lowering the threshold to 5% adds 152 flags, including 12 more cases and 140 more controls. Lowering it further to 2.5% adds another 105 flags to identify three further cases. A flag does not mean an investigation would be unnecessary or would change care.",9.7)
para(704,"The 5% proposal assumes that finding an additional case is worth about 19 false-positive flags. That trade-off needs clinical agreement. It applies to prioritising further biliary assessment, with usual emergency evaluation continuing regardless of the risk estimate.",9.7)
pdf.showPage()
start(3,"How uncertain is the comparison?")
sub(105,"Separate bootstrap check at the 5% cutoff")
para(126,"We applied step 4’s optimism correction to each metric separately. Approximate 95% confidence intervals appear in parentheses. This approach gives slightly different estimates from the out-of-bag counts.",9.6)
def val(x):return f'{100*float(x):.1f}'
def ci(i,k):
 r=next(t for t in read('s5_corrected') if (t['sample'],t['model'])==keys[i] and t['metric']==k and t['threshold']=='0.05')
 return val(r['corrected'])+' ('+val(r['lower'])+' to '+val(r['upper'])+')'
table(181,[106,141,141,141],['Measure (%)','4A, n = 432','4C, n = 432','4A, n = 463'],
 [[k[0].upper()+k[1:]]+[ci(i,k) for i in range(3)] for k in metrics],22)
para(314,"In the matched analysis the corrected sensitivity difference (4C minus 4A) was -2.9 percentage points, with an approximate 95% interval from -9.0 to +4.7. Neither model has demonstrated superior sensitivity. One extra missed case moves sensitivity by 1.49 percentage points in this sample.",9.6)
sub(386,"Why favour 4A for the next study?")
para(408,"4A could score 31 more patients, including four cases. In the matched sample at 5%, both models flagged 61 cases. Only 4A flagged three additional cases and only 4C flagged two. Both missed one case. A one-case difference alone is weak evidence for choosing a model.",9.6)
para(467,"For a different decision, 4C at 20% flagged 86 of 432 patients and had a PPV of 52.3%. It missed 22 of 67 cases. A higher threshold could prioritise a smaller group when capacity is limited, at a considerable cost in case detection.",9.6)
sub(531,"Methods and limits")
para(553,"For each patient we averaged probabilities only from bootstrap fits that omitted that patient, then applied the cutoff once. This estimates an ensemble procedure. The archive also gives the original equations’ in-sample counts and optimism-corrected estimates. Unscored patients were kept separate.",9.4)
para(619,"The paired models used the same resampling draws. The 5% threshold was proposed after examining the results. Earlier predictor screening and this choice were outside validation. Laboratory timestamps do not establish pre-imaging availability. Validate the fixed equation and threshold in independent patients before use.",9.4)
sub(703,"Methods and clinical context")
link(726,"Vickers et al. (2019)   /   Interpreting decision thresholds and net benefit","https://pmc.ncbi.nlm.nih.gov/articles/PMC6777022/")
link(745,"Noma et al. (2021)   /   Approximate intervals after optimism correction","https://pubmed.ncbi.nlm.nih.gov/34302372/")
link(764,"OBA guidelines (2022)   /   Emergency assessment after bariatric surgery","https://pmc.ncbi.nlm.nih.gov/articles/PMC9516804/")
pdf.showPage();pdf.save()
r=PdfReader(F)
assert len(r.pages)==3 and '95.5%' in r.pages[0].extract_text() and '94.4%' in r.pages[1].extract_text() and '85.8 to 98.8' in r.pages[2].extract_text()
print("Checked",F)
