const {chromium}=require('playwright'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),os=require('node:os');
// Developer-only check: Node, Playwright and Chromium; not workshop runtime dependencies.
(async()=>{
 const root=process.argv[2]||path.join(__dirname,'../../workshop/kemp_evb');
 const browser=await chromium.launch({executablePath:process.env.KEMP_CHROMIUM_PATH||'/usr/bin/chromium',headless:true,args:['--no-sandbox']});
 let errors=[];
 const page=await browser.newPage({viewport:{width:1400,height:1050}});page.on('pageerror',e=>errors.push(e.message));
 let index=fs.readFileSync(path.join(root,'index.html'),'utf8');const img=fs.readFileSync(path.join(root,'assets/kemp_states.png')).toString('base64');index=index.replace('src="assets/kemp_states.png"',`src="data:image/png;base64,${img}"`);
 await page.setContent(index);assert.equal(await page.locator('#practical .card').count(),4);await page.screenshot({path:path.join(os.tmpdir(),'kemp_workshop_landing.png')});
 const core=await browser.newPage();core.on('pageerror',e=>errors.push(e.message));await core.setContent(fs.readFileSync(path.join(root,'viewers/evb_core.html'),'utf8'));
 assert.equal(await core.locator('#hv').textContent(),'10');
 await core.locator('#h').evaluate(el=>{el.value='20';el.dispatchEvent(new Event('input'))});assert.equal(await core.locator('#hv').textContent(),'20');
 await core.locator('#a').evaluate(el=>{el.value='10';el.dispatchEvent(new Event('input'))});assert.equal(await core.locator('#av').textContent(),'10');
 const profile=await browser.newPage();profile.on('pageerror',e=>errors.push(e.message));await profile.setContent(fs.readFileSync(path.join(root,'viewers/source_profile.html'),'utf8'));assert.equal(await profile.locator('svg').count(),1);assert.match(await profile.locator('body').textContent(),/9\.572629/);
 assert.deepEqual(errors,[]);console.log('Landing, core slider events and source profile checked: no browser errors.');await browser.close();
})().catch(e=>{console.error(e);process.exit(1)});
