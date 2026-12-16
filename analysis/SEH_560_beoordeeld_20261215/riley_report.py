"""Run from OPERATE after riley.R. Aggregate inputs only."""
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
out=Path('outputs/SEH_560_beoordeeld_20261215/sample_size')
read=lambda file:list(csv.DictReader((out/file).open(encoding='utf-8')))
rows=read('riley_all.csv')
ks=[5,7,9,11,13]
rs=[.10,.15,.20,.25,.30,.40]
tab={(r['group'],int(r['parameters']),float(r['Nagelkerke_R2'])):r for r in rows}
assert len(tab)==len(rows)==150
def full(k,r=.15):return tab['Full cohort',k,r]
def panel(k,r=.15):return tab['Complete '+str(k),k,r]
def fmt(x):return f'{int(x):,}'
def val(x):return f'{float(x):.3f}'
F=out/'OPERATE_Riley_sample_size.pdf'
pdf=canvas.Canvas(str(F),pagesize=A4)
pdf.setTitle("OPERATE | How many parameters can the SEH cohort support?")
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
 tx(562,34,"SAMPLE SIZE    /    STEP 1",9,'B',teal,True)
 area(44,1,'#BED5DB')
 tx(33,76,title,19,'B')
 area(795,1,'#BED5DB')
 tx(33,814,"OPERATE  •  Development planning  •  No prediction model fitted",8.5,'A',grey)
 tx(562,814,f'{i} / 2',9,'B',teal,True)
def upper(r):return f"{math.ceil(float(r['minimum_Nagelkerke_R2'])*1000)/1000:.3f}"
start(1,"How many parameters can OPERATE support?")
para(99,"The emergency department cohort includes 560 first presentations after bariatric surgery. In 81 patients (14.5%), confirmed symptomatic gallstone disease explained the presenting pain.")
area(135,64,wash)
tx(44,154,"Plan for four predictor parameters if all laboratory inputs must be observed.",11.7,'B',teal)
tx(44,172,"Five parameters meet the criteria with all 560 patients. Only 432 have all five proposed inputs,",9.9)
tx(44,186,"including 67 cases. At that case fraction, 494 evaluable patients would be required.",9.9)
sub(225,"If all 560 patients could contribute")
para(244,"The planning assumption is Nagelkerke R² = 0.15. This is a conservative fallback because the combined model’s performance in new patients is unknown. Higher R² means a stronger expected signal.",9.6)
table(280,[94,104,121,99,111],["Parameters","Required N","Expected cases (1)","Shortfall","Min. R² (2)"],
 [[k,fmt(full(k)['required_n']),f"{float(full(k)['expected_events']):.1f}",fmt(full(k)['extra_eligible']),upper(full(k))] for k in ks],21,1)
para(424,"(1) Expected cases at the required sample size, assuming the observed 81/560 event fraction. (2) Minimum anticipated Nagelkerke R² to meet all three criteria at the available N, rounded up to 0.001. It is not a measured result.",9.1,12)
sub(477,"If each proposed input must be available")
para(495,"These nested examples use the earlier candidate order. Each row has its own observed event fraction and sample size requirement. No fields were imputed and no predictors were selected in this calculation.",9.6)
table(531,[82,99,68,95,84,101],["Parameters","Complete N","Cases","Required N","Shortfall","Min. R² (2)"],
 [[k,panel(k)['n'],panel(k)['events'],fmt(panel(k)['required_n']),fmt(panel(k)['extra_eligible']),upper(panel(k))] for k in ks],21,1)
sub(685,"How to interpret this")
para(704,"The five inputs were right upper quadrant tenderness, total bilirubin, right upper quadrant pain, ALT and age. Five parameters fit the available 432 records only if anticipated R² reaches 0.1702 (rounded up). At R² = 0.20, five would fit, while seven would still exceed the available sample.",9.7)
para(757,"Four is a planning budget for this case mix. Changing predictors or the missing-data strategy can change both the eligible sample and the event fraction. Recheck both before fitting.",9.4)
pdf.showPage()
start(2,"How much does the R² assumption matter?")
para(99,"Each cell gives the minimum number of patients for development at 81 cases per 560 patients. Read across to compare candidate parameter counts under the same assumed model strength.",9.6)
table(139,[105,72,72,72,72,72,64],["Nagelkerke R²","5","7","9","11","13","Max at 560"],
 [[f"{r:.2f}"]+[fmt(full(k,r)['required_n']) for k in ks]+[full(5,r)['max_parameters']] for r in rs],20,2)
para(297,"The last column is the statistical limit before applying the clinical ceiling of 13 inputs. Stronger assumptions require independent support. The earlier individual AUCs cannot establish the combined R².",9.3)
sub(345,"What determines the required sample size?")
para(364,"Riley’s three binary-outcome criteria target shrinkage of at least 0.90, optimism in Nagelkerke R² of at most 0.05, and a 95% margin of ±5 percentage points for the overall case fraction. The largest requirement sets the minimum.",9.6)
table(409,[190,88,84,83,84],["Five parameters at R² = 0.15","Shrinkage","Optimism","Precision","Required N"],
 [[name]+[fmt(tab[g,5,.15][h]) for h in ['n_shrink','n_optimism','n_precision','required_n']] for name,g in [('All eligible (560 / 81 cases)','Full cohort'),('Bilirubin known (476 / 75)','Bilirubin observed'),('Pain, tenderness, bilirubin (434 / 68)','Three common markers'),('Five complete inputs (432 / 67)','Complete 5'),('Murphy and tenderness (196 / 49)','Murphy and tenderness')]],19,4)
para(541,"The Murphy subset alone misses the precision target of 289 patients even before predictor effects are estimated. Same-day lab linkage does not prove availability before imaging. Complete-case estimates describe selected groups.",9.3)
sub(596,"Counting the proposed inputs")
para(615,"Starting with the five inputs on page 1, add ALP and GGT for seven, epigastric pain and AST for nine, CRP and glucose for eleven, then left upper quadrant tenderness and years since surgery for thirteen. These are illustrative sets based on the earlier analysis.",9.5)
para(667,"Each binary or single linear or log-transformed effect costs one parameter. Three pain categories cost two. Count all candidate slopes before selection, excluding the intercept. Penalisation does not guarantee sufficient information. The calculation does not establish a validation sample size.",9.5)
area(718,1,'#BED5DB')
tx(33,736,"Methods and reproducibility",9.6,"B",teal)
tx(33,751,"R 4.6.1 and pmsampsize 1.1.3. We supplied full-precision Cox–Snell R² and checked all 150 scenarios by formula.",8.9)
xx=33
for title,url in [("Riley et al., Stat Med 2019","https://pubmed.ncbi.nlm.nih.gov/30357870/"),("Riley et al., BMJ 2020","https://www.bmj.com/content/368/bmj.m441"),("R² planning guidance","https://academic.oup.com/ejcts/article/67/5/ezaf142/8120086"),("CRAN package","https://cran.r-project.org/package=pmsampsize")]:
 tx(xx,770,title,9,"B",teal)
 ww=pdfmetrics.stringWidth(title,"B",9)
 pdf.linkURL(url,(xx,H-774,xx+ww,H-759),relative=0)
 xx+=ww+20
pdf.showPage();pdf.save()
r=PdfReader(F)
assert len(r.pages)==2 and "494" in r.pages[0].extract_text() and "1,321" in r.pages[1].extract_text()
print("Verified",F)
