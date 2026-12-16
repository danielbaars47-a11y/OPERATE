"""Run from OPERATE after missing_panels.R. Aggregate inputs only."""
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
m=read('s3_missing.csv')
sc={(r['panel'],r['scenario'][0],r['basis'],float(r['Nagelkerke_R2'])):r for r in read('s3_screens.csv')}
def plan(i,j='A',b='subset',r=.15):return sc[i,j,b,r]
assert len(sc)==90 and len(m)==5
F=out/'OPERATE_SEH_missing_data.pdf'
pdf=canvas.Canvas(str(F),pagesize=A4)
pdf.setTitle("OPERATE | Missing predictors and imputation strategy")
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
 tx(562,34,"MISSING DATA    /    STEP 3",9,'B',teal,True)
 area(44,1,'#BED5DB')
 tx(33,76,title,19,'B')
 area(795,1,'#BED5DB')
 tx(33,814,"OPERATE  •  Development planning  •  No imputation or model fitting",8.5,'A',grey)
 tx(562,814,f'{i} / 3',9,'B',teal,True)

def link(y,title,url):
 tx(33,y,title,9,'B',teal)
 pdf.linkURL(url,(33,H-y-3,33+pdfmetrics.stringWidth(title,'B',9),H-y+9),relative=0)
start(1,"Can imputation justify a fifth predictor?")
para(101,"The first emergency presentation cohort includes 560 patients after bariatric surgery. In 81 (14.5%), definitive symptomatic gallstone disease explained the presenting pain. The other 479 were controls.",10,14)
area(141,84,wash)
tx(44,162,"Keep 4A as the primary candidate. The current evidence does not justify 5A.",11.4,'B',teal)
tx(44,184,"Model 5A has 432 complete records and needs 494 at its observed case fraction.",10.4,'B')
tx(44,203,"Even if every ambiguous checkbox and linked lab blank proved eligible, only 462 records",9.6)
tx(44,216,"would contribute. Their case fraction implies a requirement of 505 fully observed patients.",9.6)
sub(254,"Which patients have every input?")
names=['4A   Age and tenderness','4C   Pain and tenderness','5A   Age, pain and tenderness']
para(274,"All three options require total bilirubin and ALT. Pain is reported by the patient. Tenderness is elicited on examination. Both refer to the right upper quadrant (RUQ).",9.7)
table(315,[156,66,56,60,67,62,62],['Clinical inputs','N','Cases','Controls','Coverage','Need','Margin'],
 [[lab,g['n'],g['cases'],int(g['n'])-int(g['cases']),f"{100*int(g['n'])/560:.1f}%",g['required_n'],f"{int(g['balance']):+d}"] for lab,g in zip(names,[plan('4A'),plan('4C'),plan('5A')])],21,1)
para(421,"Need is the development sample size at anticipated Nagelkerke R² = 0.15 and the case fraction of each subset. Age is complete, so 4C and 5A cover the same patients. Age still requires one additional coefficient.",9.4)
sub(475,"Missing inputs in the original 560")
table(494,[170,112,112,135],['Input','All 560','81 cases','479 controls'],
 [[lab]+[f"{a[k]} ({float(a[p]):.1f}%)" for k,p in [('missing','pct'),('missing_cases','pct_cases'),('missing_controls','pct_controls')]] for lab,a in zip(['Age','RUQ tenderness','RUQ pain','Total bilirubin','ALT'],m)],19)
para(627,"Among the 128 patients with incomplete 5A data, 72 lacked only lab results, 42 lacked only clinical findings and 14 lacked both. Adding reported pain to 4A would exclude 31 further patients, including four cases.",9.6)
sub(690,"Who would be represented?")
para(712,"The case fraction was 15.3% in the 463 complete 4A records and 10.3% in the other 97. For 4C and 5A it was 15.5% in complete records versus 10.9% in incomplete records. Restricting analysis to complete inputs changes the case mix. These comparisons cannot establish why data are missing.",9.6,13)
para(775,"The proposed use is conditional on all required findings being available at the decision point.",9.3)
pdf.showPage()
start(2,"Which missing values could be recovered?")
sub(105,"Both lab results were recorded in 474 patients")
para(125,"Of the remaining 86, 84 lacked both bilirubin and ALT and two lacked ALT alone. The following groups are mutually exclusive. Counts reflect the current index-day linkage rules.",9.7)
table(165,[284,68,80,97],['Lab record status','Patients','Cases','Controls'],[
 ['Both results recorded','474','74','400'],['No reliable link to the index day','33','1','32'],['Blank field for one or both tests on a linked day','32','1','31'],['Multiple same-day records, order uncertain','16','5','11'],['One or both tests coded as not done','4','0','4'],['Unresolved form dependency','1','0','1']],19,1)
para(317,"The 31 patients with both tests blank were all controls. One case had bilirubin recorded and ALT blank. None of these 32 had a recorded AST, ALP or GGT result either. A blood draw alone does not establish that each liver test was ordered, performed and reported.",9.6)
sub(380,"What the clinical codes mean")
para(401,"RUQ tenderness was missing in 21 patients. The examination was marked as not performed in 17 and inapplicable in two. One record had conflicting findings and one had an unanswered checkbox group.",9.6)
para(445,"RUQ pain was missing in 40 patients. The source coded 34 as not performed and one as not asked. Five had unanswered checkbox groups. Keep these values missing until the relevant history or examination can be verified. An unmarked group cannot establish that the patient had no pain.",9.6)
sub(506,"How much could model 5A gain?")
labs=['Observed inputs only','If unanswered groups were verified','If linked blanks were also verified','All clinical data with both labs recorded','All 560 fully observed (reference only)']
table(525,[208,47,51,70,78,75],['Scenario','N','Cases','Need','Shortfall','Need*'],
 [[lab,g['n'],g['cases'],g['required_n'],max(0,-int(g['balance'])),plan('5A',i,'target')['required_n']] for lab,i in zip(labs,'ABCDE') for g in [plan('5A',i)]],19,3)
para(657,"* At the fixed 81/560 case fraction. The first requirement uses each row’s own case fraction. Both assume R² = 0.15. The first three rows are nested. The last two are separate hypothetical comparisons. A fully observed 560 would suffice, but that is not an achievable sample through routine imputation.",9.3)
para(720,"Each calculation gives full credit to every included record. Multiple imputation leaves uncertainty, so these numbers are optimistic. The difference between 494 and 505 arises because the additional 30 records include only one further case. Neither calculation gives an effective sample size after imputation.",9.4)
pdf.showPage()
start(3,"Proposed rules for development and validation")
sub(105,"1    Verify what was known at the clinical decision")
para(126,"Use the initial clinical assessment and first relevant ED blood results. Verify the encounter, order, collection and release times, including any overnight visit. Among 33 patients without a reliable lab link, six have a next-day record to check. Resolve the 16 repeated same-day records by time before using a value.",9.7)
para(181,"Same-day CT or ultrasound was recorded for 279 of 463 patients in 4A and 261 of 432 in 4C and 5A. Neither the presence nor absence of this flag establishes that blood results preceded imaging. Keep the current counts provisional for pre-imaging use.",9.7)
sub(244,"2    Use observed values first")
para(265,"With the current evidence, no blank is unequivocally eligible for routine multiple imputation. Use observed 4A inputs for the primary development proposal, with 4C as an alternative. Report eligibility and unscored patients. Restore genuinely recovered values from source records before considering imputation.",9.7)
para(320,"Keep unperformed or inapplicable examinations, unrequested tests, unresolved timing, conflicting entries and unknown dependencies outside the imputation mask. Preserve the observed outcome and all recorded inputs. Never infer a normal laboratory value or a negative examination from absence of a record.",9.7)
sub(382,"3    If source review confirms sporadic documentation loss")
para(404,"For patients in whom all required assessments were performed and available in time, consider chained equations if missingness is plausibly explained by the observed data. For binary findings use logistic imputation with coherent questionnaire constraints. For positive laboratory values use predictive mean matching after a base-2 log transformation. Use only supported donors with compatible measurements.",9.6)
para(470,"Include all model terms, observed outcome and suitable early auxiliary information in development only. Start with 50 imputations and 30 iterations per chain, with recorded seeds. Inspect traces, donor support, distributions, Monte Carlo error and missing information. Check that protected and observed cells never change. Compare against observed-only results and plausible departures from missing at random.",9.5)
sub(550,"4    Validate the actual scoring rule")
para(571,"Resample patients before imputation. Repeat imputation, preprocessing and any tuning within each training sample. For a tool requiring complete inputs, score only eligible records using observed inputs, average risks across fitted imputation models and report coverage. Never use a validation patient’s outcome to generate that patient’s prediction.",9.6)
para(632,"Compare 4A and 4C on the same eligible patients, reporting calibration, discrimination and Brier score. Modelling partial inputs at deployment would require a separately validated strategy. Revisit 5A only with new information or independently supported model strength.",9.6)
sub(693,"Methodological references")
link(714,"Riley et al.  •  BMJ 2020  •  Sample size for model development","https://www.bmj.com/content/368/bmj.m441")
link(731,"Sisk et al.  •  Stat Methods Med Res 2023  •  Development and deployment","https://pubmed.ncbi.nlm.nih.gov/37105540/")
link(748,"Wahl et al.  •  BMC Med Res Methodol 2016  •  Internal validation and imputation","https://pubmed.ncbi.nlm.nih.gov/27782817/")
link(765,"Martin et al.  •  2026 preprint  •  Information loss with missing predictors","https://arxiv.org/abs/2605.07312")
pdf.showPage();pdf.save()
r=PdfReader(F)
assert len(r.pages)==3 and '463' in r.pages[0].extract_text() and '505' in r.pages[1].extract_text() and '279' in r.pages[2].extract_text()
print("Checked",F)
