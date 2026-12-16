"""Run from OPERATE after lock_4A.R. Aggregate inputs only."""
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
F=out/'OPERATE_4A_validation_plan.pdf'
pdf=canvas.Canvas(str(F),pagesize=A4)
pdf.setTitle("OPERATE | Model 4A and external validation protocol")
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
 tx(562,34,"MODEL 4A    /    v1.0    /    STEP 8",9,'B',teal,True)
 area(44,1,'#BED5DB')
 tx(33,76,title,19,'B')
 area(795,1,'#BED5DB')
 tx(33,814,"OPERATE  •  Research use only  •  External validation pending",8.5,'A',grey)
 tx(562,814,f'{i} / 4',9,'B',teal,True)
coef=read('s8_coefficients')
examples=read('s8_examples')
plans=read('s8_planning')
assert [r['term'] for r in coef]==['intercept','age10','tender','log2_bili','log2_alt']
b=[float(r['beta']) for r in coef]
for r in examples[:-1]:
 l=b[0]+b[1]*float(r['age_years'])/10+b[2]*float(r['ruq_tenderness'])+b[3]*math.log2(float(r['bilirubin_umol_L']))+b[4]*math.log2(float(r['alt_U_L']))
 assert abs(1/(1+math.exp(-l))-float(r['probability']))<1e-12
def block(y,heading,s,limit):
 sub(y,heading)
 t=para(y+21,s,9.8,14)
 assert t<=limit,(heading,t,limit)
def box(y,title,lines):
 area(y,43+len(lines)*14,wash)
 tx(44,y+19,title,10.6,'B',teal)
 for j,line in enumerate(lines):tx(44,y+39+j*14,line,9.5,'A',navy,False,503)
start(1,'Locked model for symptomatic gallstone disease')
para(102,'Model 4A estimates whether definitive symptomatic gallstone disease explains the abdominal pain at the first emergency presentation after bariatric surgery. The equation is locked for independent evaluation. Clinical use requires further evidence.')
sub(161,'Unpenalised logistic regression   /   463 patients, 71 cases')
rows=[]
for j,(v,unit,r) in enumerate(zip(['Intercept','Age','RUQ tenderness','Total bilirubin','ALT (ALAT)'],['Constant','Per 10 years','Present vs absent','Per doubling, µmol/L','Per doubling, U/L'],coef)):
 effect='n/a' if not j else f"{float(r['adjusted_OR']):.2f} ({float(r['OR_lo']):.2f} to {float(r['OR_hi']):.2f})"
 rows.append([v,unit,f"{b[j]:.9f}",effect])
table(175,[117,137,112,163],['Term','Scale','Coefficient','Adjusted OR (95% CI)'],rows,22)
para(327,'Intervals use 1,000 patient bootstrap samples. The development fit uses everyone with the four observed inputs. The earlier 432-person fit served a matched comparison. Optimism correction applies to performance estimates. All coefficients and the intercept retain their original values.',9.3)
box(388,'Calculate the probability',[
'L = −7.227768767 + 0.320979230 × (age in years / 10) + 1.941191919 × T',
'       + 0.714146081 × log2(total bilirubin in µmol/L) + 0.196486978 × log2(ALT in U/L)',
'Probability = 1 / [1 + exp(−L)]. Multiply by 100 for a percentage. Use the supplied precision in software.'])
block(508,'What to enter','T equals 1 for right upper quadrant tenderness on palpation and 0 for documented absence. A report of pain or the Murphy sign alone cannot determine T. Use strictly positive total bilirubin and ALT. Withhold the estimate if any required value is unavailable. The calculator compares the unrounded probability with 5%.',594)
block(601,'Synthetic example','A 50-year-old with RUQ tenderness, bilirubin 16 µmol/L and ALT 32 U/L has L = 0.15734 and an estimated probability of 53.93%. With tenderness absent and all other inputs unchanged, the estimate is 14.38%.',667)
block(682,'Internal benchmarks','The optimism-corrected AUC was 0.821 (95% CI 0.772 to 0.876), Brier score 0.099, calibration slope 0.958 and calibration-in-the-large 0.007. These estimates are conditional on the predictor set. The calculator applies the original equation once. It does not average the predictions of resampled models.',779)
pdf.showPage()
start(2,'Proposed independent validation protocol')
block(110,'1    Enrol consecutive patients across independent hospitals','Recruit prospectively at hospitals outside the development network. Include adults with abdominal pain after Roux-en-Y gastric bypass, sleeve gastrectomy or one-anastomosis gastric bypass, including revisions. Enrol the first study episode per person only when it starts in the emergency department. Exclude prior cholecystectomy, concurrent treatment of the same episode elsewhere, and overlap with development patients. Resolve identity and eligibility before inclusion. Keep a screening log by site and reason.',229)
block(244,'2    Preserve the clinical decision time','Record examination time, blood collection, result release, first imaging order and first imaging result. Use the first eligible initial emergency lab results. The score time is the latest of examination and both result releases. Require it to precede the first imaging result if imaging occurs. Record whether the investigation decision had already been made. Analyse the subset scored before the order separately for decision utility. Keep same-day records without reliable sequence outside the primary timed analysis.',359)
block(375,'3    Score silently and preserve missingness','The treating team continues usual care. Research staff compute the locked score without access to the eventual diagnosis. Conceal scores from clinicians and adjudicators. Age is days from birth to presentation divided by 365.2425, rounded to two decimals. Check units, ranges, and assay limits locally. Do not assign zero to an unknown examination finding or order research-only tests to complete a score. Log unperformed tests, invalid values, unknowns, late results and uncertain timing separately.',492)
block(510,'4    Verify what caused the presenting pain','Follow all patients, including unscored patients, through three consecutive months without further contact for the pain. Review all three definitive diagnoses, subsequent visits and operative findings. For symptomatic cholecystolithiasis require a matching diagnosis and cholecystectomy, cholecystolithotomy or positive ERCP. For cholecystitis require a matching ultrasound, CT or surgical finding. Resolve ambiguous combined codes from reports. A procedure alone is insufficient.',624)
block(643,'5    Resolve competing diagnoses before linking predictions','Two blinded clinicians assess whether the episode explains the initial pain. A third resolves disagreements. Retain incidental findings and related complications. Mirror prior adjudication by separating disputed gallstone attribution or a competing independent explanation in a suspected case. Keep clear non-biliary diagnoses and assessed unexplained pain as controls. Record missing outcome assessments separately. Report excluded cases and test alternative assignments. Record active internal herniation at surgery separately from open defects.',776)
pdf.showPage()
start(3,'How many patients should be recruited?')
para(102,'These are planning scenarios. Both use the empirical distribution of the 463 original linear predictors. The reference scenario assumes perfect calibration. The transport scenario assumes a lower event rate and weaker relationship between predicted and observed risk. Neither scenario describes observed external performance.')
sub(161,'Eligible emergency presentations needed')
def line(label,k,fmt):
 return [label]+[format(float(p[k]),fmt) for p in plans]
table(174,[237,146,146],['Planning assumption','Reference','Transport'],[
 line('Event rate among evaluable patients','rate','.1%'),line('True calibration slope','slope','.2f'),
 line('Timely score availability','coverage','.1%'),line('Follow-up among scored patients','retention','.0%'),
 line('Required evaluable patients','scored',',.0f'),line('Expected cases at that size','expected_events',',.0f'),
 line('Eligible patients to recruit','recruits',',.0f'),line('If variance increases by 20%','illustrative_DE_1.2',',.0f')],19,7)
sub(376,'Evaluable sample required for each proposed precision target')
targ=[('Calibration-in-the-large','0.15 log odds','n_CITL'),('Calibration slope','0.15','n_slope'),('Observed / expected ratio','0.15','n_OE'),('AUC','0.05','n_AUC'),('Sensitivity at 5%','5 percentage points','n_sens'),('Standardised net benefit at 5%','0.05','n_stdNB'),('Gain over investigating all at 5%','1 net case per 100','n_gain')]
table(390,[193,136,100,100],['Measure','95% CI half-width','Reference','Transport'],[[name,goal]+[f"{int(v[k]):,}" for v in plans] for name,goal,k in targ],19,1)
para(564,'The largest requirement determines the target. For independent patients, divide by the expected fractions with timely scores and complete follow-up. The 20% inflation illustrates additional variance. It is not an estimate of actual hospital clustering. These precision targets are proposals for investigator agreement.',9.4)
box(627,'Provisional target for a multicentre network',[
'Plan for about 3,500 eligible presentations under the transport assumptions, or about 4,200 if a 20%',
'variance inflation is appropriate. The smaller scenario needs 2,306. Neither total guarantees precision.'])
para(728,'Before recruitment, use independent feasibility data to update expected case mix, test availability, losses, hospital volumes and clustering. Simulate the intended site structure and register the final sample target without looking at validation performance. The accompanying methods file provides the calculations.',9.4)
pdf.showPage()
start(4,'Analysis and decisions after validation')
block(108,'Primary evaluation','Freeze eligibility, adjudication, timing and statistical definitions before linking predictions to outcomes. Report the proportion scored on time among all eligible patients, and the number with evaluable outcomes. Compare the scored and unscored groups by site, anatomy, case mix and outcomes. Use timely complete scores with observed outcomes for the primary performance estimates. Keep missing outcomes separate from controls.',210)
block(220,'Calibration and discrimination','Report observed versus expected cases, calibration-in-the-large with the original logit as an offset, and a calibration slope with a free intercept. Show a flexible calibration curve with confidence bands, risk distribution and detail around 5%. Estimate ROC AUC, Brier score and a prevalence-only comparator. Report 95% intervals. Evaluate centre-specific results and differences by age, sex, anatomy and time since surgery when supported.',326)
block(338,'Clinical utility and safety','Use ≥5% as the prespecified research threshold for targeted biliary investigation. Tabulate TP, FP, TN, FN, sensitivity, specificity, PPV and NPV. Compare net benefit with investigating all or none on the same denominator. Report paired gains at 5% and exploratory decision curves from 1% to 30%. Review false negatives, concurrent diagnoses, internal herniation across risk groups and urgent outcomes. Repeat with all unscored patients hypothetically investigated. Do not infer the safety of discharge.',461)
block(474,'Uncertainty and sensitivity analyses','Plan 2,000 paired bootstrap resamples. For inference conditional on participating sites, resample patients within hospitals. With sufficient sites, resample hospitals then patients for generalisation across sites. Report site heterogeneity and unstable estimates. Examine unknown timing, missing outcomes, competing diagnoses and differences in diagnostic verification by score. Avoid imputing unperformed tests or reference outcomes.',579)
block(594,'Keep validation separate from model updating','Publish the original model results first. If calibration differs, examine intercept adjustment, then intercept and slope updating as a separately labelled analysis requiring further validation. Agree acceptable errors and missed-case consequences with clinicians and patients before reviewing validation outcomes. If justified, evaluate impact prospectively before routine use. Secure approvals and data agreements before recruitment.',701)
sub(714,'Method references')
for x,y,t,url in [(33,738,'OPERATE study, Table 1','https://pmc.ncbi.nlm.nih.gov/articles/PMC10514148/'),(286,738,'Riley et al. 2024, external validation','https://www.bmj.com/content/384/bmj-2023-074820'),(33,761,'Riley et al. 2024, validation sample size','https://www.bmj.com/content/384/bmj-2023-074821'),(286,761,'TRIPOD+AI reporting guideline','https://www.bmj.com/content/385/bmj-2023-078378')]:
 tx(x,y,t,9,'B',teal);pdf.linkURL(url,(x,H-y-3,x+222,H-y+10),relative=0)
pdf.showPage();pdf.save()
p=PdfReader(str(F))
assert len(p.pages)==4 and all(len(pg.extract_text())>1000 for pg in p.pages)
assert p.pages[0].extract_text().count("log2(")==2
print("Checked four pages and base-2 notation")
