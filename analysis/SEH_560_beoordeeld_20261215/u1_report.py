"""Aggregate report and restricted-free sharing archive. Run from OPERATE after u1.R and u1_figures.R."""
import os,csv,pathlib,math,io,zipfile,hashlib
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit
from pypdf import PdfReader,PdfWriter
os.umask(0o077)
O=pathlib.Path("outputs/SEH_560_beoordeeld_20261215/univariable")
A=pathlib.Path(__file__).parent
def read(n):
 with open(O/(n+'.csv'),encoding="utf-8") as f:return list(csv.DictReader(f))
assoc,perf,pair,ops,nonlin=[read(k) for k in ['associations','performance','paired','thresholds','functional_form']]
P=[r for r in perf if r['group']!='Available']
V={r['id']:r for r in perf if r['group']=='Available'}
assert len(P)==5 and len(V)==21 and len(assoc)==22 and len(ops)==312
for k,f in [('A','Arial'),('B','Arial Bold')]:fm.registerFont(TTFont(k,'/System/Library/Fonts/Supplemental/'+f+'.ttf'))
buf=io.BytesIO()
c=canvas.Canvas(buf,pagesize=A4)
W,H=A4
navy='#15344B'; teal='#006961'; muted='#405C70'; light='#E9F5F2';grey='#F2F5F7';line='#C7D9DF'
def tx(x,t,s,n=9,font='A',col=navy,place='left',maxw=None):
 s=str(s)
 if maxw and fm.stringWidth(s,font,n)>maxw:n=n*maxw/fm.stringWidth(s,font,n)
 assert n>=7.0,(s,n)
 c.setFillColor(HexColor(col));c.setFont(font,n)
 {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[place](x,H-t,s)
def area(x,y,w,h,col):
 c.setFillColor(HexColor(col));c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def para(t,s,n=10,gap=14,col=muted):
 for j,row in enumerate(simpleSplit(s,'A',n,525)):tx(34,t+j*gap,row,n,'A',col)
 return t+(j+1)*gap
def header(i,section,title):
 tx(34,33,'OPERATE    /    SEH     +     15 DEC 2026',9,'B',teal)
 tx(561,33,section.upper(),9,'B',teal,'right')
 area(34,43,527,1,line)
 tx(34,73,title,19,'B',navy,maxw=525)
 area(34,798,527,1,line)
 tx(34,815,'OPERATE   /   Exploratory single-predictor models   /   Internal research use',8,'A',muted)
 tx(561,815,str(i).zfill(2),9,'B',teal,'right')
def sub(t,s):tx(34,t,s,12,'B',teal)
def table(y,widths,head,rows,h=21,size=9,left=(0,),bands=()):
 assert sum(widths)==527
 for i,row in enumerate([head]+rows):
  x=34
  area(x,y,527,h,navy if not i else light if i in bands else grey if i%2 else '#FFFFFF')
  assert len(row)==len(widths)
  for j,(s,w) in enumerate(zip(row,widths)):
   tx(x+5 if j in left else x+w-5,y+h/2+size*.35,s,size,'B' if not i or j==0 else 'A','#FFFFFF' if not i else navy,'left' if j in left else 'right',w-9)
   x+=w
  y+=h
 area(34,y,527,.6,line)
 return y
def F(x,n=3):return f'{float(x):.{n}f}' if x else '–'
def pf(x):return '<0.001' if float(x)<0.001 else F(x)
def pct(x):return f'{100*float(x):.1f}%' if x else '–'
def CI(r,n=3):return F(r['lower'],n)+' to '+F(r['upper'],n)
def ciA(r):return F(r['auc_low'])+' to '+F(r['auc_high'])
def done():c.showPage()
header(1,"Matched comparisons","Can one finding predict gallstone disease?")
para(97,"Among 560 people presenting to the emergency department (ED) with abdominal pain after bariatric surgery, 81 (14.5%) had confirmed symptomatic gallstone disease explaining the first presentation. Each model used one predictor.")
area(34,139,527,64,light)
tx(44,158,"Right upper quadrant (RUQ) tenderness is the most widely recorded of the leading signs.",10.7,'B',teal,maxw=505)
tx(44,176,"It was available in 539 patients. In the matched sample, its advantage over bilirubin or spontaneous",10)
tx(44,190,"RUQ pain was small and uncertain. Murphy’s sign was documented in only 199 patients.",10)
sub(230,"Comparisons within the same patients")
para(248,"Rows 1–3 include 434 patients with 68 cases. Rows 4–5 include 196 patients with 49 cases. Each model was refitted on its respective comparison sample. The groups overlap.",9.6)
table(284,[127,52,98,63,58,66,63],["Single predictor","AUC","95% CI","AUC corr.","Brier corr.","Intercept","Slope"],
 [[r['marker'],F(r['auc_app']),ciA(r),F(r['auc_corrected']),F(r['brier_corrected']),F(r['citl_oob']),F(r['slope_oob'])] for r in P],h=22,bands=(4,5))
para(434,"AUC measures how well predictions rank cases above controls. Intervals describe apparent AUC. Corrected AUC and Brier scores account for bootstrap optimism. Lower Brier scores indicate smaller probability errors. Calibration uses held-out predictions. Ideal intercept and slope are 0 and 1.",9.3,13)
sub(495,'How uncertain are the differences?')
rows=[]
for r,b in zip(pair[::2],pair[1::2]):
 assert r['metric']=='AUC' and b['metric']=='Brier'
 rows.append([r['first']+' minus '+r['second'],F(r['difference']),CI(r),F(b['difference'],4),CI(b,4)])
table(510,[174,52,97,68,136],["Within-sample contrast","Δ AUC","95% CI","Δ Brier","95% CI"],rows,h=21,size=8.8,bands=(4,))
para(635,"Paired differences use the same patients and bootstrap draws. Positive AUC differences and negative Brier differences favour the first model. All eight intervals for the apparent differences include zero. This does not establish equivalence.",9.6)
sub(695,"What a negative finding means")
para(715,"Among all patients with recorded RUQ tenderness status, 43 of 96 with tenderness (44.8%) and 35 of 443 without recorded tenderness (7.9%) had the target diagnosis. Requiring recorded tenderness would miss 35 of 78 assessable cases. Three further cases lacked this assessment.",10)
para(772,"This outcome cannot establish whether a patient is free of internal herniation or other causes of abdominal pain.",9.2,12,teal)
done()
header(2,"Available observations","Individual performance and calibration")
para(96,"Each row uses everyone with a usable value for that predictor. Differences between rows can reflect differences in case mix. Use the matched results on page 1 for direct comparisons.",9.8)
order=[1,3,21,7,13,12,15,17,20,6,16,19,2,4,9,5,8,10,11,14,18]
table(137,[130,53,43,86,56,52,56,51],['Predictor','Cases / N','AUC','95% CI','AUC corr.','Brier corr.','Intercept','Slope'],
 [[r['marker'],r['events']+' / '+r['n'],F(r['auc_app']),ciA(r),F(r['auc_corrected']),F(r['brier_corrected']),F(r['citl_oob']),F(r['slope_oob'])] for r in [V[str(i)] for i in order]],h=21.5,size=8.5,bands=(1,2,3,13))
sub(638,"Why apparent performance can be misleading")
para(658,"Murphy’s sign was recorded in 50 of 81 cases (61.7%) and 149 of 479 controls (31.1%). The case fraction was 25.1% when the sign was recorded and 8.6% when unavailable. The observed performance may not generalize to patients who lack a recorded result.",9.6)
para(710,"The estimated direction reversed in 303 of 1,000 resamples for pain duration and 313 for time since surgery. Their negative held-out slopes show unstable prediction. Six pain-course resamples and three left upper quadrant (LUQ) tenderness resamples were unusable because of sparse categories.",9.6)
para(769,"CIs refer to apparent AUC. Near chance, a refitted direction can make percentile intervals misleading. See page 5.",9.1,12,teal)
done()
header(3,"Available observations","Unadjusted associations")
para(96,"Positive clinical signs are compared with absence. Laboratory contrasts use log base 2 for the indicated doublings. For pain course, both comparisons use continuous pain as the reference. The global test has two degrees of freedom.",9.7)
allrows=[]
for i in order:
 for j,r in enumerate([a for a in assoc if int(a['id'])==i]):
  comp=r['contrast'].replace(' vs continuous','').replace('Flares','Continuous with flares')
  allrows.append([r['marker'] if not j else '',comp,r['missing'] if not j else '',F(r['OR'],2),CI(r,2),pf(r['p']) if not j else '',pf(r['q']) if not j else ''])
table(144,[127,110,48,46,96,50,50],['Predictor','Contrast','Missing','OR','95% CI','p','q'],allrows,h=21,size=8.7,left=(0,1))
sub(656,"Interpretation")
para(677,"An odds ratio (OR) describes the change in odds per stated contrast. OR magnitude depends on units. A large OR can coexist with poor discrimination. The exact risk intervals for each binary or categorical group are provided in the accompanying data.",9.6)
para(728,"Two-sided Wald tests give nominal 95% confidence intervals and one p-value per predictor. The q-values use the Benjamini-Hochberg adjustment across 21 global tests. This adjustment cannot account for choosing candidates after seeing earlier analyses.",9.6)
done()
header(4,"Exploratory thresholds","How many cases could be missed?")
para(97,"The primary comparison includes 68 cases and 366 controls. Each threshold represents a hypothetical probability for prioritising further biliary investigation. The models were evaluated separately. No threshold was selected for clinical use.",9.8)
rr=[r for r in ops if r['group']=='Primary' and r['method']=='OOB weighted']
table(151,[123,54,60,62,54,54,51,69],['Predictor','Cutoff','Sens.','Spec.','PPV','NPV','Missed','Net / 100'],
 [[r['marker'] if j%6==0 else '',pct(r['threshold'])]+[pct(r[k]) for k in ['sensitivity','specificity','ppv','npv']]+[F(r['fn'],1),F(float(r['net_benefit'])*100,2)] for j,r in enumerate(rr)],h=22,size=9,bands=(1,7,13))
sub(599,"What the numbers mean")
para(619,"Sensitivity is the fraction of cases flagged. Specificity is the fraction of controls below the cutoff. Positive and negative predictive values (PPV and NPV) depend on the case mix. Missed cases are weighted averages per 68 cases across held-out predictions, so fractional values are expected.",9.6)
para(672,"The tenderness model assigns two risk levels per fit. Moving the threshold between them does not change classification. At a 15% threshold it missed 32 of 68 cases on average. A low threshold such as 5% flagged nearly everyone.",9.6)
para(727,"Net benefit per 100 equals 100 × (true positives − false positives × threshold odds) / sample size. This assumes a hypothetical action and trade-off. The analysis does not measure outcomes of changing clinical practice.",9.6)
done()
header(5,"Study methods","What was estimated and checked")
parts=[
("Population and target","The reviewed 15 December 2026 cohort contains one first study episode per person after bariatric surgery. Seven of the initially eligible 88 cases were excluded after record review. All 479 eligible controls were retained. A case required a supported definitive gallstone diagnosis explaining the presenting pain. Confirmation could occur later in the same episode. Differential diagnostic work-up may influence outcome ascertainment."),
("Scope and measurement","The 20 previously shortlisted markers and clinical Murphy sign were fitted separately by maximum-likelihood logistic regression. Murphy was an exploratory exception to the earlier missingness limit. A region left unchecked within an answered examination group can count as negative. This differs from a documented explicit denial. Patients with an unavailable predictor received no prediction from that model."),
("Missing data and timing","We used observed predictors. Imputing the sole input using other clinical variables would change how the model is used. A same-day unique laboratory registration was required. Sixteen patients had repeated records and 33 lacked a reliable link. A further 35 had no usable bilirubin in the unique record. Result availability before imaging cannot be established. No missing finding was assumed normal."),
("Shape of the association","We compared each of 11 continuous terms with a natural cubic spline on its model scale, using knots at the 10th, 50th and 90th percentiles. The separate 11-test family suggested nonlinearity for lipase (q <0.001), ALT (0.027) and GGT (0.023). Lipase showed poor ranking despite its positive linear coefficient on the log scale. Raw ALP and AST fits were sensitive to influential observations. No fitted shape was selected by these tests."),
("Internal validation","For each model we drew 1,000 patient bootstrap samples with replacement and refitted the model. Matched comparisons used common draws. We subtracted average bootstrap training minus original-sample performance from apparent AUC and Brier score. The 95% percentile intervals use apparent refits and paired contrasts. Near chance, changing the sign of a weak coefficient can give optimistic interval limits. No corrected interval or external validation is claimed."),
("Calibration and clinical interpretation","Each patient received total weight one across predictions from resamples that omitted them. We estimated calibration-in-the-large with the prediction logit as offset and calibration slope with a free intercept. A slope below 1 suggests overly extreme predictions. Unstable slopes need caution. Decision curves compare hypothetical investigation strategies. No model was assessed as a means of excluding internal herniation."),
("Limits of this analysis","Candidate choice followed earlier inspection of outcomes. Resampling measures optimism for the fixed models only. It cannot remove the effects of earlier screening. Comparisons are exploratory. Confirm the results in independent patients with uniform documentation and reliable laboratory time stamps before considering clinical use.")
]
t=101
for title,body in parts:
 tx(34,t,title,11.3,'B',teal)
 t=para(t+16,body,9.45,12.4)+14
assert t<=710,t
tx(34,t,'Reading the fitted equations',11.3,'B',teal)
para(t+17,"For one input x, predicted risk = 1 / (1 + exp(−[intercept + coefficient × x])). The table of coefficients uses the available sample for each predictor. Use 1 for presence and 0 for absence, age in decades, and log base 2 of the value for doubling contrasts. For pain course only, add the coefficient for the applicable category to the intercept. Continuous pain uses the intercept alone.",9.45,12.4)
done()
header(6,"Baseline by outcome","Who contributed to each model?")
para(97,"Values are n / observed N (%) or median [Q1, Q3] on the original scale. For continuous variables the units are shown beside the marker. More than one pain location can be present in the same person.",9.8)
T=[]
for i in order:
 for j,r in enumerate([a for a in assoc if int(a['id'])==i]):
  label=r['marker']+(' ('+r['unit']+')' if r['unit'] else '')
  if i==12:label=['Pain course, attacks','Pain course, flares'][j]
  if i==15:label='Pain lasting ≤24 h'
  T.append([label,r['cases_distribution'],r['controls_distribution'],r['missing_cases'],r['missing_controls']])
table(139,[148,130,130,57,62],['Marker','Cases (81)','Controls (479)','NA cases','NA controls'],T,h=21.5,size=8.6)
sub(663,"Availability differs by outcome")
para(684,"Among patients with recorded clinical Murphy sign, 30 of 48 positive findings and 20 of 151 negative findings were in cases. Of 361 missing recordings, 358 were coded unknown. Even a negative recorded Murphy sign left an observed case fraction of 13.2%.",9.6)
para(743,"A missing value (NA) includes an unavailable investigation, a non-applicable field, an unknown answer or unresolved timing. The accompanying tables distinguish these reasons. Flares indicate continuous pain with episodic worsening.",9.6)
done()
c.save()
pdf=PdfWriter()
pdf.append(PdfReader(io.BytesIO(buf.getvalue())))
figs=['flow','forest','roc','curves','decision']
for stem in figs:
 f=O/'figures'/(stem+'.pdf')
 assert f.is_file()
 pdf.append(str(f))
pdf.add_metadata({'/Title':'OPERATE | Single-predictor models for symptomatic gallstone disease','/Author':'OPERATE research analysis'})
doc=O/'OPERATE_SEH_univariable.pdf'
with open(doc,'wb') as fp:pdf.write(fp)
pages=PdfReader(doc).pages
assert len(pages)==11 and '539' in pages[0].extract_text() and 'Leukocytes' in pages[1].extract_text()
print('Pages',len(pages))
