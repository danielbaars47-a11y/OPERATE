"""Run from OPERATE after decision_curve.R and decision_plot.R. Aggregate inputs only."""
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
out=Path('outputs/SEH_560_beoordeeld_20261215/models')
read=lambda file:list(csv.DictReader((out/(file.removesuffix('.csv')+'.csv')).open(encoding='utf-8')))
F=out/'OPERATE_SEH_decision_analysis.pdf'
pdf=canvas.Canvas(str(F),pagesize=A4)
pdf.setTitle("OPERATE | Decision curve analysis of 4A")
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
 tx(562,34,"DECISION CURVE    /    STEP 7",9,'B',teal,True)
 area(44,1,'#BED5DB')
 tx(33,76,title,19,'B')
 area(795,1,'#BED5DB')
 tx(33,814,"OPERATE  •  Research use only  •  Internal validation",8.5,'A',grey)
 tx(562,814,f'{i} / 2',9,'B',teal,True)
from PIL import Image
plot=out/'OPERATE_SEH_decision_curve.png'
im=Image.open(plot)
assert abs(im.width-175/25.4*300)<2 and abs(im.height-146/25.4*300)<2
a=[{k:float(v) for k,v in r.items()} for r in read('s7_curve')]
h=[{k:float(v) for k,v in r.items()} for r in read('s7_selected')]
assert len(a)==117 and len(h)==8
def close(x,y):assert math.isclose(x,y,abs_tol=1e-9)
for v in a:
 q=v['threshold']
 close(v['NB_all'],100*(71/463-q)/(1-q))
 close(v['NB_none'],0)
 close(v['NB_4A'],v['apparent']-v['optimism'])
 close(v['gain_all'],v['NB_4A']-v['NB_all'])
 close(v['equiv_avoided'],v['gain_all']*(1-q)/q)
 close(v['OOB_gain_all'],100*(v['TN']*q/(1-q)-v['FN'])/463)
 close(v['policy_gain_all'],463/560*v['OOB_gain_all'])
 assert (v['gain_all']>0)==(q>=.0275) and v['gain_none']>0
 assert v['gain_none_lo']>0 and (v['gain_all_lo']>0)==(q>=.07)
assert all(v in a for v in h)
start(1,"Does model 4A improve biliary investigation decisions?")
para(103,"The decision is whether to pursue targeted biliary investigation after the first clinical assessment and laboratory results. Among 463 emergency patients with all four predictors, 71 had definitive symptomatic gallstone disease explaining their presenting pain. Each strategy is compared in the same patients.")
area(154,66,wash)
tx(44,175,"At 5%, the advantage over investigating everyone remains uncertain",11,'B',teal)
tx(44,193,"Net benefit was 11.50 per 100 with 4A, 10.88 with investigating all and 0 with investigating none.",9.6)
tx(44,208,"The estimated gain over investigating all was 0.62 per 100 (approximate 95% CI −0.29 to 1.50).",9.6)
pdf.drawImage(str(plot),46,H-232-420,width=503.4,height=420)
sub(682,"Reading the curves")
para(703,"At a chosen threshold, the highest curve in panel a gives the largest estimated net benefit. Model 4A led both alternatives at the evaluated thresholds from 2.75% through 30%. Investigating everyone had a slight advantage from 1% through 2.5%. These crossings are descriptive and do not determine a clinical cutoff.")
para(759,"Panel b shows the gain over investigating everyone. Shading gives approximate pointwise intervals. It crosses zero at 5%. The dashed vertical guides mark the same 5% threshold on different horizontal scales.",9.1)
pdf.showPage()
start(2,"What changes when the threshold rises?")
para(104,"A 5% threshold values finding one additional gallstone case as highly as avoiding 19 unnecessary investigations. At 10%, that ratio falls to nine. Compare policies within each row because the value placed on an unnecessary investigation changes across rows.")
sub(160,"Net benefit per 100 scored patients")
def fmt(x):return f"{x:.2f}".replace('-','−')
table(174,[66,63,59,61,177,103],['Threshold','4A','All','None','4A minus all (95% CI)','Cases below / 71'],
 [[f"{100*v['threshold']:g}%"]+[fmt(v[k]) for k in ['NB_4A','NB_all','NB_none']]+[fmt(v['gain_all'])+' ('+fmt(v['gain_all_lo'])+' to '+fmt(v['gain_all_hi'])+')',str(int(v['FN']))+' / 71'] for v in h],20,2)
para(376,"Net benefit was corrected for optimism. The last column comes from a separate analysis that averaged predictions from bootstrap fits that omitted each patient. Integer counts therefore do not reproduce the corrected curves exactly. Each patient was classified once at each threshold.",9.3)
sub(438,"What the 5% decision would mean")
para(460,"In that separate analysis, 325 of 463 patients would be flagged. Of the 138 below 5%, 134 were controls and four had gallstone disease. At 10%, 173 would be flagged and 16 cases would fall below the cutoff. The larger gain at 10% does not establish that missing 12 additional cases is acceptable.")
para(517,"At 5%, the corrected gain is equivalent to avoiding 11.8 unnecessary investigations per 100 at equal case detection (95% CI −5.5 to 28.5). This is a weighted comparison. Actual procedures avoided and outcomes of changes in care were not measured.")
sub(580,"Coverage and interpretation")
para(602,"Of 560 patients, 97 lacked a score, including 10 cases. If all 97 were investigated and the 5% rule applied to the other 463, 422 would be flagged. In this illustrative out-of-bag scenario, net benefit per 100 was 10.51 versus 9.96 for investigating all and 0 for none. This assumes the same trade-off for unscored patients.")
para(661,"Same-day labs may have become available only after imaging. Prior model selection and threshold choice were outside resampling. Internal herniation occurred on both sides of 5%. The model cannot establish safety for discharge or replace assessment for other urgent diagnoses.")
para(720,"Methods     Net benefit = 100 × [TP − FP × t / (1 − t)] / N. We subtracted mean optimism across 1,000 bootstrap refits. Approximate 95% intervals use paired bootstrap differences shifted by model optimism. No simultaneous inference or external validation.",8.9,12)
for x,title,url in [(33,'Vickers et al. (2019), interpreting decision curves','https://pmc.ncbi.nlm.nih.gov/articles/PMC6777022/'),(306,'Noma et al. (2021), bootstrap uncertainty','https://pubmed.ncbi.nlm.nih.gov/34302372/')]:
 tx(x,774,title,8.4,'B',teal);pdf.linkURL(url,(x,H-778,x+235,H-761),relative=0)
pdf.showPage();pdf.save()
p=PdfReader(str(F))
assert len(p.pages)==2 and all(len(pg.extract_text())>800 for pg in p.pages)
print("All 117 rows checked, report pages",len(p.pages))
