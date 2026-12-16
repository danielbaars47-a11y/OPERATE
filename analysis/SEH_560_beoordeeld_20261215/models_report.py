"""Run from OPERATE after models.R. Aggregate inputs only."""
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
keys=[('common','4A'),('common','4C'),('common','5A'),('available','4A')]
perf={(r['sample'],r['model'],r['metric']):r for r in read('performance')}
co={(r['sample'],r['model'],r['term']):r for r in read('coefficients')}
def metric(i,k):
 return perf[keys[i]+(k,)]
def val(v,d=3):return f'{float(v):.{d}f}'
def pt(i,k,d=3):return val(metric(i,k)['corrected'],d)
def ci(r,d=3):
 return val(r['corrected'],d)+' ('+val(r['lower'],d)+' to '+val(r['upper'],d)+')'
F=out/'OPERATE_SEH_validation.pdf'
pdf=canvas.Canvas(str(F),pagesize=A4)
pdf.setTitle("OPERATE | Emergency department model validation")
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
 tx(562,34,"INTERNAL VALIDATION    /    STEP 4",9,'B',teal,True)
 area(44,1,'#BED5DB')
 tx(33,76,title,19,'B')
 area(795,1,'#BED5DB')
 tx(33,814,"OPERATE  •  Research use only  •  Internal validation",8.5,'A',grey)
 tx(562,814,f'{i} / 3',9,'B',teal,True)

def link(y,title,url):
 tx(33,y,title,9,'B',teal)
 pdf.linkURL(url,(33,H-y-3,33+pdfmetrics.stringWidth(title,'B',9),H-y+9),relative=0)
start(1,"Which model should OPERATE take forward?")
para(101,"The outcome was confirmed symptomatic gallstone disease explaining abdominal pain at the first emergency presentation after bariatric surgery. Clinical review identified 81 cases among 560 patients (14.5%).",10,14)
area(141,82,wash)
tx(44,162,"Recommend 4A for external validation.",12,'B',teal)
tx(44,183,"Age, right upper quadrant tenderness, total bilirubin and ALT were recorded in 463 patients.",10,'B')
tx(44,202,"Requiring reported pain as a fifth input reduced coverage by 31 patients. Its estimated AUC",9.8)
tx(44,215,"gain was 0.008, with a paired 95% interval spanning a small loss and a gain of 0.040.",9.8)
sub(252,"Head-to-head comparison in the same 432 patients")
para(273,"All three models were fitted and internally validated in the same 67 cases and 365 controls. Each includes RUQ tenderness on examination, total bilirubin and ALT. RUQ means right upper quadrant.",9.6)
table(313,[127,127,137,69,69],['Additional inputs','AUC (95% CI)','Brier score (95% CI)','Intercept','Slope'],
 [[lab,ci(metric(i,'AUC')),ci(metric(i,'Brier')),pt(i,'CITL'),pt(i,'Slope')] for i,lab in enumerate(['4A   Age','4C   RUQ pain','5A   Age and RUQ pain'])],22,1)
para(421,"Higher AUC and lower Brier score are better. The prevalence-only Brier score was 0.132. A calibration intercept near zero suggests little average bias. Slopes just below one suggest some overfitting. These summary measures cannot establish accurate calibration at every risk level.",9.5)
sub(493,"How much did performance differ?")
pairs=read('paired.csv')
def contrast(a,b,k):
 return next(r for r in pairs if r['first']==a and r['second']==b and r['metric']==k)
table(512,[157,171,201],['First minus second','AUC difference (95% CI)','Brier difference (95% CI)'],
 [[a+' compared with '+b,ci(contrast(a,b,'AUC')),ci(contrast(a,b,'Brier'),4)] for a,b in [('4C','4A'),('5A','4A'),('5A','4C')]],20)
para(613,"5A had the highest AUC and lowest prediction error. Each paired interval includes zero. A benefit from collecting pain location remains possible. The data do not establish superiority or equivalence.",9.6)
sub(675,"4A with all available records")
para(696,"In 463 patients, including 71 cases, 4A achieved a corrected AUC of "+ci(metric(3,'AUC'))+" and a Brier score of "+pt(3,'Brier')+". The calibration intercept was "+pt(3,'CITL')+" and the slope was "+pt(3,'Slope')+". This separate estimate reflects a different patient mix and cannot rank the models.",9.7)
para(758,"All performance estimates above include optimism correction from 1,000 patient bootstrap samples. Intervals are approximate and conditional on the fixed predictor choices.",9.1,12)
pdf.showPage()
start(2,"Model equations and clinical trade-offs")
sub(107,"Fitted coefficients for research replication")
para(127,"Use the last column to reproduce the proposed 4A model. The first three columns are the paired comparison fits. All estimates come from standard maximum-likelihood logistic regression.",9.7)
def beta(i,k):
 r=co.get(keys[i]+(k,))
 return val(r['beta'],6) if r else '—'
terms=[('intercept','Intercept'),('age10','Age in years / 10'),('tender','RUQ tenderness, present = 1'),('pain','RUQ pain, present = 1'),('log2_bili','Log base 2 of total bilirubin (µmol/L)'),('log2_alt','Log base 2 of ALT (U/L)')]
table(168,[193,84,84,84,84],['Term','4A  •  432','4C  •  432','5A  •  432','4A  •  463'],
 [[lab]+[beta(i,k) for i in range(4)] for k,lab in terms],20)
para(330,"Multiply each coded input by its coefficient, then add the intercept to obtain L. The estimated probability is 1 / (1 + exp(−L)). Code an absent finding as zero. Leave unrecorded findings missing. A dash means the model omits that input. Use the full-precision coefficients in the archive for replication.",9.5)
sub(400,"Adjusted associations for 4A in 463 patients")
def OR(k):
 r=co[keys[3]+(k,)]
 return [val(r['adjusted_OR'],2),val(r['OR_lo'],2)+' to '+val(r['OR_hi'],2)]
table(422,[245,110,174],['Change in predictor','Odds ratio','Bootstrap 95% CI'],
 [[lab]+OR(k) for k,lab in [('age10','Ten years older'),('tender','RUQ tenderness present vs absent'),('log2_bili','Doubling of total bilirubin'),('log2_alt','Doubling of ALT')]],19)
para(538,"With the other inputs held fixed, the largest estimated contrast was for RUQ tenderness. The ALT interval includes one. These associations depend on the chosen scales and do not establish causal effects.",9.6)
sub(604,"Why favour 4A?")
para(627,"The 4A inputs cover 82.7% of the cohort, compared with 77.1% for 4C and 5A. Of the 31 additional patients covered by 4A, four were cases. The earlier sample size assessment supported both four-term models under the working assumption of Nagelkerke R² = 0.15. Five terms required 494 patients at the matched case fraction.",9.7)
para(704,"4C remains a reasonable alternative where pain location is consistently documented. Its performance was close to 5A with one fewer coefficient. Treat 5A as exploratory. The model choice here reflects coverage, sample size and uncertainty in the performance differences.",9.7)
pdf.showPage()
start(3,"Clinical utility and limits of validation")
sub(106,"Net benefit per 100 patients in the matched comparison")
para(126,"Thresholds represent hypothetical preferences for further biliary investigation. A net benefit of 8 means the equivalent of eight correctly prioritised cases per 100 patients after weighting false positives. Investigating nobody gives zero at every threshold.",9.5)
net=read('net_benefit.csv')
table(181,[102,83,83,83,98,80],['Risk threshold','4A','4C','5A','Investigate all','None'],
 [[str(t)+'%']+[pt(i,'NB'+str(t),2) for i in range(3)]+[val(next(x['all_per100'] for x in net if x['sample']=='common' and x['metric']=='NB'+str(t)),2),'0.00'] for t in (5,10,15,20,25,30)],19)
para(335,"At 10%, 5A had the highest estimated benefit. At 20–30%, 4C had the highest. All three exceeded both default strategies at these six thresholds by point estimate. The ranking varied with the threshold and clinical benefit remains unconfirmed. No threshold was selected.",9.6)
sub(405,"Internal validation")
para(425,"We refitted all three fixed models on each of 1,000 common patient samples drawn with replacement. A separate set of 1,000 samples assessed 4A in all 463 eligible records. Every refit converged. For each measure, we subtracted the mean bootstrap training minus original-sample result from the apparent estimate.",9.6)
para(483,"Approximate 95% intervals shift bootstrap percentiles by the estimated optimism. Differences use matched draws. Intercepts use the model logit as an offset, slopes allow a free intercept. We assessed fixed specifications only. Earlier outcome-informed screening and the final preference for 4A were outside resampling.",9.6)
sub(558,"Limits before external validation")
para(580,"Missing data restricted the analysis to observed inputs. The 97 patients outside 4A included 10 cases. Laboratory results were linked by index date. The time they became available relative to imaging remains unverified. In the 463-patient fit, mean predicted risk was 10.7% at ALT 18–24 U/L versus 7.7% observed. The earlier suggestion of nonlinearity warrants further evaluation.",9.5)
para(652,"Validate the locked equation in an independent cohort, with timestamped inputs and the same outcome definition. This model cannot establish that an internal hernia is absent or justify stopping further assessment.",9.6)
sub(714,"Methods")
link(736,"Collins et al.  •  BMJ 2024  •  Internal validation, Box 2","https://www.bmj.com/content/384/bmj-2023-074819")
link(753,"Noma et al.  •  Stat Med 2021  •  Intervals for optimism-corrected estimates","https://pubmed.ncbi.nlm.nih.gov/34302372/")
link(770,"Vickers et al.  •  Diagn Progn Res 2019  •  Decision curve interpretation","https://pmc.ncbi.nlm.nih.gov/articles/PMC6777022/")
pdf.showPage();pdf.save()
r=PdfReader(F)
assert len(r.pages)==3 and '0.819' in r.pages[0].extract_text() and '-7.227769' in r.pages[1].extract_text() and '7.95' in r.pages[2].extract_text()
print("Checked",F)
