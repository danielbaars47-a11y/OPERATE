"""Run from OPERATE after panels.R. Aggregate inputs only."""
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
panels={r['id']:r for r in read('s2_counts.csv')}
sc={(r['id'],r['prevalence_basis'],float(r['Nagelkerke_R2'])):r for r in read('s2_scenarios.csv')}
assert len(panels)==13 and len(sc)==104
def plan(i,r=.15,b='observed'):return sc[i,b,r]
def upper(v):return f'{math.ceil(float(v)*1000)/1000:.3f}' if v else '—'
F=out/'OPERATE_SEH_predictor_panels.pdf'
pdf=canvas.Canvas(str(F),pagesize=A4)
pdf.setTitle("OPERATE | Emergency department predictor panels")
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
 tx(562,34,"PREDICTOR PANELS    /    STEP 2",9,'B',teal,True)
 area(44,1,'#BED5DB')
 tx(33,76,title,19,'B')
 area(795,1,'#BED5DB')
 tx(33,814,"OPERATE  •  Development planning  •  No prediction model fitted",8.5,'A',grey)
 tx(562,814,f'{i} / 3',9,'B',teal,True)

def link(y,title,url):
 tx(33,y,title,9.3,'B',teal)
 pdf.linkURL(url,(33,H-y-3,33+pdfmetrics.stringWidth(title,'B',9.3),H-y+9),relative=0)
start(1,"Which inputs should we take forward?")
para(101,"The goal is to identify symptomatic gallstone disease that explains the presenting abdominal pain at the first emergency visit after bariatric surgery. Clinical review confirmed 81 cases among 560 patients (14.5%).",10.1,14)
area(141,84,wash)
tx(44,162,"Primary proposal   /   Four inputs at the first assessment with blood results",11.4,'B',teal)
tx(44,184,"Age   +   right upper quadrant tenderness   +   total bilirubin   +   ALT",11.7,'B')
tx(44,206,"All four were recorded for 463 patients (82.7%), including 71 cases and 392 controls.",10)
sub(254,"Why these four?")
para(275,"Age was recorded for everyone. Tenderness captures a clinical examination finding. Bilirubin and alanine aminotransferase (ALT) provide two liver blood measurements with modest rank correlation (ρ = 0.34, n = 474). This combination keeps the clinical examination and laboratory results in a single model.",9.9,14)
para(332,"Reported right upper quadrant pain is distinct from tenderness on examination (ρ = 0.41, n = 504). Adding it costs one parameter and leaves 31 fewer observed records, including four fewer cases. If pain history is essential, panel 4C retains both findings and both tests by leaving out age.",9.9,14)
sub(407,"What the available sample can support")
para(428,"The working assumption is Nagelkerke R² = 0.15. Required N uses each panel’s observed case fraction. The last column repeats the calculation at the full cohort rate of 81/560.",9.7)
main=['4A','4C','4D','5A','7A']
table(469,[202,76,62,93,96],['Selected panels','Observed N','Cases','Required N','N at 14.5%'],
 [[lab,panels[i]['n'],panels[i]['events'],plan(i)['required_n'],plan(i,b='target')['required_n']] for lab,i in zip(['4A   Proposed clinical and lab inputs','4C   Pain in place of age','4D   Clinical inputs only','5A   Add reported pain to 4A','7A   Add ALP and GGT to 5A'],main)],20,1)
para(611,"The four-input proposal meets all three development criteria under both assumptions. Replacing ALT with AST (4E) gives the same number of records. We favour ALT for continuity with the earlier shortlist. Accuracy has yet to be compared.",9.7)
sub(683,"What could change the decision?")
para(704,"At R² = 0.10, even 4A would require 606 patients at its observed case fraction. None of the 13 panels meets that weaker scenario. A stronger assumption of 0.20 would support 5A but still leaves 7A short. The literature provides no direct estimate for this population.",9.7)
para(759,"Confirm the timing of blood results and agree on missing-data handling before fixing the final inputs. A gallstone model alone cannot establish that an internal hernia is absent.",9.5)
pdf.showPage()
start(2,"Availability of all 13 candidate combinations")
para(101,"Each row requires every listed input to be observed. All inputs cost one slope under the proposed coding. The comparison uses the adjudicated, unimputed first-visit data. No model was trained to choose the panels.",9.7)
labels=['4A   Age, RUQ tenderness, bilirubin, ALT','4B   Age, RUQ tenderness, bilirubin, RUQ pain','4C   RUQ tenderness, bilirubin, ALT, RUQ pain','4D   Age, RUQ tenderness, RUQ pain, duration','4E   As 4A with AST replacing ALT','4F   As 4A with Murphy replacing tenderness','5A   4A plus RUQ pain','5B   4D plus epigastric pain','5C   4A plus ALP','5D   4E plus RUQ pain','7A   5A plus ALP and GGT','7B   5A plus epigastric pain and CRP','7C   5B plus years since surgery and vomiting']
table(146,[220,40,47,54,51,55,62],['Panel and inputs','N','Cases','Controls','Need','Margin','Min. R²'],
 [[lab,g['n'],g['events'],g['controls'],plan(i)['required_n'],f"{int(plan(i)['balance']):+d}",upper(plan(i)['min_R2'])] for lab,(i,g) in zip(labels,panels.items())],21,1)
para(461,"Need is the required N at R² = 0.15 for the observed case fraction. Margin is observed N minus required N. Minimum R² is rounded up to 0.001. Panel 4F fails the precision requirement alone (296 needed), so there is no feasible R² at that case fraction.",9.3,12.5)
sub(522,"Where records are lost")
para(543,"Panel 4A retains 71/81 cases (87.7%) and 392/479 controls (81.8%). Of 97 incomplete records, 76 lack a usable laboratory input only, 11 lack a clinical input only and 10 lack both. Requiring clinical Murphy sign in place of tenderness reduces coverage to 173/560. An unrecorded finding remains unknown.",9.6)
para(606,"Panel 5C preserves 462 observations with ALP, yet it still falls 37 patients short. The largest clinical-only panel with five inputs (5B) falls 11 short. Coverage alone cannot establish predictive value. Tests recorded on the index date may have become available after imaging.",9.6)
sub(673,"Coding for a future model")
para(693,"RUQ means right upper quadrant. Pain comes from history and tenderness from examination. Duration compares ≤24 with >24 hours. Age is per decade, time since surgery per year and positive laboratory values per doubling. Binary findings use absence as reference. Bilirubin means total bilirubin.",9.4)
para(748,"AST and ALT are aminotransferases. ALP is alkaline phosphatase, GGT is gamma-glutamyl transferase and CRP is C-reactive protein. AST and ALT correlate (ρ = 0.68, n = 473). Pairwise correlation cannot tell us whether either adds predictive value.",9.2,12)
pdf.showPage()
start(3,"How strong a model should we anticipate?")
area(96,65,wash)
tx(44,117,"Use Nagelkerke R² = 0.15 for planning and 0.10 for a weaker model.",11.6,'B',teal)
tx(44,137,"The targeted search found no independent validation of a matching pre-imaging model in",9.8)
tx(44,151,"post-bariatric emergency patients. These values remain assumptions.",9.8)
sub(188,"How closely do published studies match OPERATE?")
link(211,"Thunnissen et al.  •  J Clin Med 2023  •  Table 2 and Figure 2","https://www.mdpi.com/2077-0383/12/12/4162")
para(228,"Among 177 Dutch primary care referrals, 64 had stones or sludge on ultrasound. Four symptom variables yielded a development AUC of 0.73. The study did not establish that the stones caused the pain or externally validate the model in an emergency cohort.",9.4,12.5)
link(280,"Faikhongngoen et al.  •  Diagnostics 2022  •  Tables 2–3 and Figure 2","https://www.mdpi.com/2075-4418/12/9/2246")
para(297,"The five-item ED Chole Score had an AUC of 0.74 (95% CI 0.67–0.81) in 244 patients with suspected acute cholecystitis, including 86 cases. It included Murphy sign and AST. Its outcome is narrower and it lacks independent validation in our population.",9.4,12.5)
link(346,"Haal et al.  •  Obes Surg 2022  •  UPGRADE","https://pubmed.ncbi.nlm.nih.gov/35143012/")
para(363,"The 78 events among 959 bariatric patients describe disease developing over 24 months. The question here is whether gallstone disease explains pain already present at the emergency visit.",9.4,12.5)
link(401,"van Olst et al.  •  Obes Surg 2023  •  OPERATE","https://pmc.ncbi.nlm.nih.gov/articles/PMC10514148/")
para(418,"This earlier report combined emergency and outpatient presentations in 441 people from the same study. It offers context for diagnosis and follow-up. It cannot provide independent validation.",9.4,12.5)
sub(467,"What the reported AUCs would imply at 81 cases in 560 patients")
grid=read("s2_auc_sensitivity.csv")
table(482,[129,80,80,80,80,80],["Hypothetical AUC","0.68","0.70","0.73","0.74","0.75"],[[name]+[f"{float(row[col]):.4f}" for row in grid if row["AUC"] in ('0.68','0.7','0.73','0.74','0.75')] for name,col in [('Cox–Snell R²','CS_R2'),('Nagelkerke R²','Nagelkerke_R2')]],19,2)
para(559,"The calculation assumes normally distributed scores of equal variance in cases and controls and correct calibration. Under these assumptions AUC 0.73 is consistent with the 0.15 fallback. Neither the AUC nor the implied R² was measured in this cohort.",9.4)
para(617,"Riley criteria use the largest sample needed for shrinkage ≥0.90, optimism in Nagelkerke R² ≤0.05 and a 95% margin of ±5 percentage points for prevalence. Count every candidate slope under consideration. Screening many models and keeping the best can add optimism beyond these calculations.",9.4)
sub(682,"Methods and supporting material")
link(703,"Riley et al.  •  BMJ 2020  •  Development sample size","https://www.bmj.com/content/368/bmj.m441")
link(721,"Riley, Van Calster and Collins  •  Stat Med 2021  •  Approximation from AUC","https://pubmed.ncbi.nlm.nih.gov/33283904/")
link(739,"Martin et al.  •  Eur J Cardiothorac Surg 2025  •  Choosing an anticipated R²","https://pmc.ncbi.nlm.nih.gov/articles/PMC12106283/")
para(764,"The companion archive contains the targeted search record, R script, aggregate counts and all 104 scenarios.",8.9)
pdf.showPage();pdf.save()
r=PdfReader(F)
assert len(r.pages)==3 and '463' in r.pages[0].extract_text() and '7C' in r.pages[1].extract_text() and '0.1505' in r.pages[2].extract_text()
print("Checked",F)
