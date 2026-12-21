// discussion/astra-lab-meeting/build/make.mjs
import fs from 'node:fs'
import path from 'node:path'
import {Presentation,PresentationFile} from '@oai/artifact-tool'
import {createCanvas} from '@napi-rs/canvas'
import a from './science.mjs'
import b from './interpretation.mjs'
const slides=[...a,...b], B=import.meta.dirname, home=path.resolve(B,'../../..'), panels=JSON.parse(fs.readFileSync(B+'/panels.json')), out=B+'/'+process.argv[2]
fs.mkdirSync(out)
let index='# BAP1 chromatin analysis with Astra 6.3\n\nZara Alibhai · Ferguson Lab · UC San Diego\n\n[Editable PowerPoint](BAP1.pptx) · [PDF preview](BAP1.pdf)\n\nSlides 1–26 form the talk. Slides 27–30 cover chemistry, accessibility, pair detection and RNA thresholds. The manuscript language and experimental priorities are proposals for the lab.\n\nThe plots are high-resolution crops of the linked original PDFs. Open the first PDF under a figure to see its full caption and neighboring panels. Tables and annotations are editable in PowerPoint. All paths below are relative to this index. Speaker notes give vault-root paths.\n\nMutant minus control is the default direction. Points mean percentage points. Adult deep EM-seq and evoC reuse the same 24 mice in four pools per genotype. Chromosome intervals describe genomic sensitivity with samples fixed. Pool and library intervals address sample variation. None accounts for every exploratory choice.\n\n'
const p=Presentation.create({slideSize:{width:1280,height:720}}), ink='#102E47', teal='#007364',muted='#456078',wine='#96365B',font='Arial',serif='Georgia',ctx=createCanvas(1,1).getContext('2d')
let slide, num
function measure(t,sz,face,bold){ctx.font=(bold?'bold ':'')+sz+'px "'+face+'"';return ctx.measureText(t).width}
function text(name,t,x,y,w,h,size,color=ink,bold=false,face=font,align='left',single=false){
 if(single)while(measure(t,size,face,bold)>w*.976&&size>18)size-=.5
 const s=slide.shapes.add({name,geometry:'textbox',position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}})
 s.text=t;s.text.style={typeface:face,fontSize:size,bold,color,alignment:align,verticalAlignment:'middle',insets:{top:0,left:0,right:0,bottom:0},wrap:single?'none':'square',autoFit:'none'}
}
function pic(id,x,y,w,h){const [src,r]=panels[id],width=Math.min(w,h*r),height=width/r
slide.images.add({name:id,blob:fs.readFileSync(B+'/plots/'+id+'.png'),alt:src+' — '+slides[num-1].title,contentType:'image/png',fit:'contain',position:{left:x+(w-width)/2,top:y+(h-height)/2,width,height}})}
function grid(d,accent){
 const rows=d.data.length,columns=d.widths.length, rh=d.compact?49:rows==5?63:rows==4?72:82,ht=rh*rows, top=(d.compact?361:354)-ht/2
 const table=slide.tables.add({rows,columns,left:62,top,width:1156,height:ht,columnWidths:d.widths.map(v=>11.56*v),values:d.data})
 table.styleOptions={bandedRows:false,headerRow:false,firstColumn:false}
 table.borders.assign({fill:'#FFFFFF',width:2,style:'solid'})
 for(let r=0;r<rows;r++){table.rows[r].height=rh;for(let c=0;c<columns;c++){
 let cell=table.getCell(r,c),bold=c===0||r===0||c===columns-1&&!d.compact,sz=r?(d.compact?24:26):22
 while(measure(d.data[r][c],sz,font,bold)>11.56*d.widths[c]-32&&sz>18)sz-=.5
 cell.fill=r===0?ink:r%2?'#EFF4F6':'#F8FAFB'
 cell.anchor='center';cell.margins={left:13,right:12,top:3,bottom:3}
 cell.text.style={typeface:font,bold,fontSize:sz,color:r===0?'#FFFFFF':c===columns-1&&!d.compact?accent:ink,alignment:c===0?'left':'center',verticalAlignment:'middle'}
 }}
 text('Reading',d.take,65,d.compact?550:538,1144,103,27,accent,true)
}
for(const [i,d] of slides.entries()){
 num=i+1;slide=p.slides.add();slide.background.fill='#FFFFFF'
 let accent=num>=18&&num<=22?wine:teal
 let section=num<=3?'Investigation':num<=17?'Biology':num<=22?'Corrections':num<=26?'Discussion':'Backup'
 let refs=[...new Set([...(d.pic?[panels[d.pic][0]]:[]),...d.refs].map(r=>path.normalize('research/'+r)))]
 for(let r of refs)if(!fs.existsSync(home+'/'+r))console.log('missing',num,r)
 let label=String(num).padStart(2,'0')
 let source=d.pic?panels[d.pic][0].split('/').at(-1).replace('.pdf',''):''
 let src=(d.pic&&!d.src.includes(source)?source+'   ·   ':'')+d.src
 text('Source',src,61,665,962,34,17,muted)
 text('Folio',section+'     /     '+label,1025,665,190,34,17,accent,true,font,'right',true)
 slide.speakerNotes.text=[...d.n.map(t=>'• '+t),'','Repository sources',...refs].join('\n')
 index+='## '+label+' · '+d.title+'\n\n'+d.src+'\n\n'+d.n[1]+' '+d.n[2]+'\n\n'+d.n[4]+'\n\n'+refs.map(r=>'- ['+r+'](../../'+encodeURI(r)+')').join('\n')+'\n\n'
 if(num===1){
 text('Topic','Chromatin analysis with Astra 6.3',60,53,510,50,26,teal,true)
 text('Opening result',d.title,58,118,509,355,47,ink,false,serif)
 text('Ranking','Ranked by normal H3K27ac',61,427,502,54,24,muted)
 text('Credit','Zara Alibhai',61,517,500,49,31,ink,true)
 text('Affiliation','Ferguson Lab  /  UC San Diego',61,567,500,44,23,muted)
 pic(d.pic,588,116,653,465);continue}
 text('Conclusion',d.title,59,30,1167,70,46,ink,false,serif,'left',true)
 text('Comparison',d.sub,62,106,1154,63,24,muted)
 if(d.kind==='table')grid(d,accent)
 else if(d.kind==='list'){
 d.rows.forEach(([k,v],j)=>{let y=191+j*151
 text('Label '+j,k,62,y,316,125,31,accent,true)
 text('Explanation '+j,v,388,y,823,125,27,ink)})}
 else if(d.kind==='decide'){
 d.rows.forEach(([k,q,v],j)=>{let y=205+j*224
 text('Number '+j,k,59,y-5,120,88,60,teal,false,serif)
 text('Decision '+j,q,197,y,1020,66,35,ink,true,font,'left',true)
 text('Question '+j,v,198,y+69,1002,118,27,muted)})}
 else if(d.kind==='wide'){pic(d.pic,53,184,1174,355);if(num===30)text('Color key','Blue shows early samples, purple shows adult subsets and orange shows all seven adults per genotype.',62,505,1156,37,21,muted);text('Reading',d.take,63,548,1154,100,26,teal,true)}
 else if(d.kind==='broad'){pic(d.pic,52,171,1176,485)}
 else if(d.kind==='partner'){
 pic('geometry',98,173,561,106);pic('partner',41,283,717,322);pic('key',125,608,395,37)
 text('Key',d.lead,814,201,382,100,33,teal,true)
 text('Share',d.body,814,327,390,124,28,ink)
 text('Total',d.end,814,466,390,103,26,muted);text('Intervals','Bars show 95% chromosome intervals.',815,587,402,60,20,muted)}
 else{
 pic(d.pic,42,182,723,460)
 text('Key result',d.lead,805,200,417,89,43,accent,true,font,'left',true)
 text('Explanation',d.body,807,295,404,168,28,ink)
 text('Qualification',d.end,807,477,405,138,25,muted)}
}
fs.writeFileSync(out+'/sources.md',index)
fs.writeFileSync(out+'/inventory.json',JSON.stringify(slides,null,2))
await (await PresentationFile.exportPptx(p)).save(out+'/BAP1.pptx')

