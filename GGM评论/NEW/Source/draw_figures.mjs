// Rebuild both SVGs with "node draw_figures.mjs" (no packages required).
// Optional print and Word exports with Inkscape on PATH and "node draw_figures.mjs --export".
import {readFileSync, writeFileSync, mkdirSync} from 'node:fs'
import {fileURLToPath} from 'node:url'
import {execFileSync} from 'node:child_process'
process.chdir(fileURLToPath(new URL('.',import.meta.url)))
mkdirSync('../Figures',{recursive:true})
const raw=readFileSync('Figure_1_data.csv','utf8').trim().split(/\r?\n/).slice(1)
const data=raw.map(r=>{let [p,v,g,x,l,h]=r.split(',');return {p,v,g,x:+x,l:+l,h:+h}})
if(data.length!==12) throw Error('Expected 12 source records')
const green='#007263', blue='#394C7F', ink='#172e38', muted='#435961', wine='#993F20',
 grid='#d0dbe0', grey='#f4f7f7', pale='#E3F3EC', warm='#FBEDE4', white='#ffffff'
let s=''
const W=1200
function start(height,name,description) {
 s='<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="'+(180*height/W)+'mm" viewBox="0 0 '+W+' '+height+'" font-family="Arial, Helvetica, sans-serif" font-variant-numeric="tabular-nums">\n<title>'+name+'</title><desc>'+description+'</desc>\n'
 rect(0,0,W,height,white)
}
function rect(x,y,w,h,c) { s+='<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+c+'"/>\n' }
function line(x1,y1,x2,y2,c=grid,w=2,dash='') {s+='<line x1="'+x1+'" x2="'+x2+'" y1="'+y1+'" y2="'+y2+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+(dash||'none')+'"/>\n'}
function dot(x,y,r,c){s+='<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'"/>\n'}
function t(x,y,txt,size=26,col=ink,b=400,anchor='start',extra=''){
 s+='<text x="'+x+'" y="'+y+'" fill="'+col+'" font-size="'+size+'" text-anchor="'+anchor+'" font-weight="'+b+'" '+extra+'>'+txt.replaceAll('&','&amp;')+'</text>\n'
}
function section(a,b,y){t(12,y,a,35,ink,700);t(61,y,b,32,ink,700)}
function exportFigure(n){
 let fn='../Figures/Figure_'+n
 writeFileSync(fn+'.svg',s+'</svg>\n')
 if(process.argv.includes('--export')){
  execFileSync('inkscape',[fn+'.svg','--export-filename='+fn+'.pdf'])
  execFileSync('inkscape',[fn+'.svg','--export-width=3000','--export-filename='+fn+'.png'])
 }
}
start(1120,'Temperature, mosquito life stages and dengue outcomes','Published contrasts in Leiden parks and residential areas, and two outcomes in the Yogyakarta trial. Scales differ by panel.')
section('a','Air temperature in Leiden',44)
dot(674,35,11,green); t(696,44,'Parks',25,green,700)
rect(808,24,21,21,blue);t(844,44,'Residential areas',25,blue,700)
const ax=(v)=>290+(v-16)*105
for (let i=16;i<=24;i+=2){line(ax(i),78,ax(i),238,grid,1.6);t(ax(i),272,i+'',24,muted,400,'middle')}
for(let [i,label] of ['Mean','Maximum'].entries()){
 let [a,b]=data.filter(d=>d.p==='a'&&d.v.startsWith(label)).map(d=>d.x)
 const y=115+i*90
 t(61,y+8,label,27,ink,500);line(ax(a),y-14,ax(b),y+14,muted,2.5)
 dot(ax(a),y-14,11,green);rect(ax(b)-10,y+4,20,20,blue)
 t(ax(a)-21,y-6,a.toFixed(1),25,green,700,'end')
 t(ax(b)+21,y+22,b.toFixed(1),25,blue,700)
}
line(290,239,1130,239,muted);t(710,306,'Air temperature (°C)',25,ink,400,'middle')
line(12,338,1188,338,grid)
section('b','Where each mosquito life stage was recorded in Leiden',387)
t(61,443,'Observation',24,muted,700)
t(542,443,'Share of each row total',24,muted,700,'middle')
t(935,443,'Parks',24,green,700,'end');t(1178,443,'Residential areas',24,blue,700,'end')
const left=290, bw=508
for(let [i,v] of [...new Set(data.filter(d=>d.p==='b').map(d=>d.v))].entries()){
 let [a,b]=data.filter(d=>d.v===v).map(d=>d.x)
 let y=498+i*64, w=bw*a/(a+b)
 t(61,y+9,v,26,ink);rect(left,y-18,w,36,green);rect(left+w,y-18,bw-w,36,blue)
 if(w>0){line(left+w,y-18,left+w,y+18,white,3); t(left+w/2,y+8,(100*a/(a+b)).toFixed(1)+'%',23,white,700,'middle')}
 t(left+w+(bw-w)/2,y+8,(a===0?'100':(100*b/(a+b)).toFixed(1))+'%',23,white,700,'middle')
 t(935,y+9,a.toLocaleString('en-US'),27,green,700,'end')
 t(1178,y+9,b.toLocaleString('en-US'),27,blue,700,'end')
}
line(290,671,798,671,muted)
for (let i=0;i<=4;i++) {let x=left+bw*i/4;line(x,671,x,678,muted);t(x,704,25*i+'%',23,muted,400,'middle')}
line(12,732,1188,732,grid)
section('c','Mosquito abundance and dengue in Yogyakarta',784)
t(61,838,'Trial outcome',24,muted,700);t(1168,838,'Ratio (95% CI)',24,muted,700,'end')
const logx=x=>392+Math.log(x/0.1)*452/Math.log(16)
for(let k of [0.1,0.2,0.5,1,1.5]){
 let x=logx(k);line(x,855,x,1035,k===1?ink:grid,k===1?2.4:1.4,k===1?'7,5':'');t(x,1066,k===1?'1.0':k+'',23,muted,400,'middle')
}
for(let [i,d] of data.filter(d=>d.p==='c').entries()){
 let y=897+i*91, c=i?wine:ink
 t(61,y-5,d.v,26,ink,600);t(61,y+25,d.g,24,muted)
 line(logx(d.l),y,logx(d.h),y,c,4)
 for(let x of [d.l,d.h])line(logx(x),y-11,logx(x),y+11,c,3)
 dot(logx(d.x),y,11,c)
 t(1168,y+9,d.x.toFixed(2)+' ('+d.l.toFixed(2)+'–'+d.h.toFixed(2)+')',26,c,700,'end')
}
line(logx(.10),1035,logx(1.6),1035,muted);t(620,1106,'Intervention relative to control (log scale)',25,ink,400,'middle')
exportFigure(1)
start(1145,'Guns, Germs and Steel in a municipal decision','Three decisions feed a follow-up matrix. The original benefit and the concern are assessed separately. A missing outcome remains open.')
const mid=(x,y,m,sz=26,c=ink,b=400)=>t(x,y,m,sz,c,b,'middle')
function arrowdown(x,y,y2){line(x,y,x,y2-10,muted,2.6);s+='<path fill="'+muted+'" d="M'+x+' '+y2+'l-9 -14h18Z"/>\n'}
section('a','What must be agreed before the work begins?',44)
line(15,73,1185,73,ink,2)
let cols=[
 ['Guns',blue,'Who can respond?','Verify the warning and','assign it to an operator.','Track time to review.'],
 ['Germs',wine,'What should change?','Match the outcome to the','biological mechanism.','Set a criterion for success.'],
 ['Steel',green,'Who will return?','Fund the repair and the','next inspection.','Set a follow-up date.']]
cols.forEach(([head,c,question,one,two,metric],i)=>{
 const x=208+i*392
 mid(x,122,head,36,c,700)
 mid(x,172,question,27,ink,700)
 mid(x,217,one,26);mid(x,252,two,26)
 mid(x,303,metric,24,c,700)
 if (i>0)line(x-196,95,x-196,324,grid,2)
 line(x,332,x,365,muted,2.6)
})
line(208,365,992,365,muted,2.6)
arrowdown(600,365,401)
rect(16,404,1168,78,ink);mid(600,454,'Reassess the environmental service and the original warning',31,white,700)
section('b','What does the follow-up show?',550)
mid(710,606,'Did the warning resolve?',28,ink,700)
line(268,624,1180,624,muted)
mid(490,667,'Yes',27,ink,700);mid(953,667,'No',27,ink,700)
mid(121,744,'Was the',26,ink,700);mid(121,776,'service',26,ink,700);mid(121,808,'retained?',26,ink,700)
t(246,770,'Yes',26,ink,700,'end');t(246,945,'No',26,ink,700,'end')
function block(x,y,bg,head,row1,row2,co) {
 rect(x,y,451,163,bg)
 t(x+21,y+43,head,27,co,700)
 t(x+21,y+89,row1,25,ink);t(x+21,y+123,row2,25,ink)
}
block(266,690,pale,'Both criteria met','Document the result and','resume routine checks.',green)
block(729,690,grey,'Warning persists','Protect the service and revisit','the suspected source.',ink)
block(266,864,grey,'Service lost','Restore the benefit and check','that the warning stays resolved.',ink)
block(729,864,warm,'Neither criterion met','Review the design and the','response with both teams.',wine)
line(16,1056,1185,1056,grid,2)
t(23,1100,'Missing or inconclusive measurement?',26,ink,700)
t(543,1100,'Keep the case open and include it when due.',26,ink)
exportFigure(2)
