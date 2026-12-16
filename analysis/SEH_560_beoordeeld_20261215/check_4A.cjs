// Run from OPERATE. No network or temporary patient data files. Only synthetic browser inputs.
const fs=require("node:fs"),vm=require("node:vm"),cp=require("node:child_process"),path=require("node:path"),assert=require("node:assert/strict");
const file=path.join(__dirname,'OPERATE_4A_calculator.html');
const src=fs.readFileSync(file,'utf8').split('<script>')[1].split('const el=id')[0];
const score=vm.runInNewContext(src+';score4A');
if(process.argv.includes('--parity')){
 const pr=cp.spawnSync("Rscript",["--vanilla","analysis/SEH_560_beoordeeld_20261215/lock_4A.R","--pipe-test"],{encoding:"utf8"});
 if(pr.status!==0) throw Error("R check failed. No record values logged.");
 let arr;
 try {arr=JSON.parse(pr.stdout)}catch{throw Error("Invalid private test stream")}
 assert.equal(arr.length,463);
 let max=0,ml=0,mis=0;
 for(const r of arr){
  const res=score(r.age_years,r.ruq_tenderness,r.bilirubin_umol_L,r.alt_U_L);
  if(!res)throw Error('Missing expected prediction');
  max=Math.max(max,Math.abs(res.p-r.p));ml=Math.max(ml,Math.abs(res.lp-r.lp));mis+=Number(res.flag!==(r.p>=.05))
 }
 assert.ok(max<1e-12 && ml<1e-12 && mis===0);
 console.log('HTML vs original fit | n=463 | max absolute probability error',max,'| max logit error',ml,'| threshold mismatches',mis);
}
if(process.argv.includes('--ui')) (async()=>{
 const {chromium}=require('playwright');
 const browser=await chromium.launch({executablePath:process.env.CHROME_BIN||'/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',headless:true,args:['--disable-background-networking']});
 try{
 for (const [width,height] of [[1150,940],[390,844]]){
  const pg=await browser.newPage({viewport:{width,height},offline:true});const errors=[];
  pg.on('pageerror',e=>errors.push(e.message));pg.on('request',req=>{if(!req.url().startsWith('file:')) errors.push('nonlocal request')});
  await pg.goto(require('node:url').pathToFileURL(path.resolve(file)).href);
  const text=id=>pg.locator('#'+id).textContent();
  const fill=(id,v)=>pg.fill('#'+id,String(v));
  const calc=()=>pg.click('.primary');
  assert.equal(await text('result'),'—');
  await pg.click('#example');assert.equal(await text('result'),(100*score(50,1,16,32).p).toFixed(2)+'%');
  assert.ok(await pg.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
  await pg.screenshot({path:'tmp/pdfs/4A_'+width+'.png',fullPage:true});
  await fill('age','50,0');assert.equal(await text('result'),'—');await calc();assert.ok((await text('result')).endsWith('%'));
  await pg.check('[value="?"]'); await calc();assert.equal(await text('result'),'—');
  await pg.check('[value="0"]');
  for(const [id,value] of [['alt','0'],['bili','-1'],['bili','<4'],['age','17'],['bili',''],['bili','1e2'],['bili','12,3,4']]){
   await pg.click('#example');await fill(id,value);await calc();assert.equal(await text('result'),'—');assert.ok(await text('error'));
  }
  await pg.click('#example');await pg.check('[value="0"]');await fill('bili','1001');await calc();assert.match(await text('error'),/range/);
  const target=Math.log(.05/.95);
  for(const sign of [-1,1]){
   const bili=2**((target+sign*1e-6-score(50,0,1,32).lp)/.714146081276461);
   await fill('bili',bili);await calc();assert.equal(await text('status'),sign===1?'At or above 5%':'Below 5%');
   assert.equal(await text('result'),sign===1?'>5.00%':'<5.00%')
  }
  await pg.click('[type=reset]');assert.equal(await text('result'),'—');assert.equal(await pg.inputValue('#alt'),'');
  assert.deepEqual(errors,[]);await pg.close();console.log("Passed offline browser tests at width",width);
 }
 }finally{await browser.close()}
})().catch(err=>{console.error(err.message);process.exitCode=1});
