// Render the four numerical examples from gallery.py. No network or external images.
const fs = require('node:fs'), path = require('node:path'), zlib = require('node:zlib')
const {createCanvas} = require('@napi-rs/canvas')
const base = process.argv[2]
if (!base) throw Error('node scripts/gallery.cjs <gallery output directory>')
const read = name => fs.readFileSync(path.join(base, name),'utf8').trim()
const rows = name => read(name).split(/\r?\n/).slice(1).map(r=>r.split(',').map(Number))
function frame(text, index=-1) {
  const all=text.trim().split('ITEM: TIMESTEP').slice(1)
  const lines=all.at(index).trim().split(/\r?\n/)
  const box=lines.slice(4,7).map(l=>l.trim().split(/\s+/).map(Number)).map(([a,b])=>b-a)
  const atoms=lines.slice(8).map(l=>l.trim().split(/\s+/).map(Number)).sort((a,b)=>a[0]-b[0])
  if (atoms.length!==Number(lines[2])) throw Error('incomplete frame')
  return atoms.map(a=>a.slice(2,5).map((x,i)=>x+a[5+i]*box[i]))
}
const water=frame(read('demo/water/traj.dump')), crystal=frame(read('fcc/traj.dump'))
const chains=frame(read('chain/traj.dump'))
const slit=frame(zlib.gunzipSync(fs.readFileSync(path.join(__dirname,'../examples/slit.dump.gz'))).toString(),90)
const rdf = name=>rows(name).map(([a,b,n,g])=>[(a+b)/2,g])
const W=rdf('demo/oxygen/rdf.csv'), F=rdf('crystal/rdf.csv')
const C=rows('size/means.csv').map(r=>[r[1],r[3]])
const S=rows('wall/density.csv').map(([a,b,n,d])=>[(a+b)/2,d*1000])
const colors=['#4ee2cc','#87baff','#ffb668','#d7a2ff']
const inks=['#00796f','#2259ae','#b74a0b','#7941ad']
let canvas,ctx
function start(w,h,fill) {
  canvas=createCanvas(w,h);ctx=canvas.getContext('2d')
  ctx.fillStyle=fill;ctx.fillRect(0,0,w,h)
}
function save(name){fs.writeFileSync(path.join(base,name+'.png'),canvas.toBuffer('image/png'))}
function label(x,y,s,size,color,bold=false,align='left',mono=false){
  ctx.font=(bold?'bold ':'')+size+'px '+(mono?'"Consolas","DejaVu Sans Mono",monospace':'"Segoe UI","DejaVu Sans",sans-serif')
  ctx.fillStyle=color;ctx.textAlign=align;ctx.textBaseline='middle';ctx.fillText(String(s),x,y)
}
function line(a,b,color,width=1){
  ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b);ctx.strokeStyle=color;ctx.lineWidth=width;ctx.stroke()
}
function disk(x,y,r,fill){
  ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);ctx.fillStyle=fill;ctx.fill()
}
function tint(hex,f){
  const c=[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16))
  return 'rgb('+c.map(v=>Math.round(f<1?v*f:v+(255-v)*(f-1))).join(',')+')'
}
function marble(x,y,r,color,z){
  const g=ctx.createRadialGradient(x-.34*r,y-.42*r,.02*r,x,y,r)
  const v=1+Math.max(-.32,Math.min(.06,z*.026))
  for(const [d,f] of [[0,1.96],[.12,1.55],[.37,1.05],[.73,.78],[.95,.36],[1,.65]]){
    g.addColorStop(d,tint(color,f*v))
  }
  disk(x,y,r,g)
}
function scene(x,y,scale,angle,elev){
  const objects=[]
  function project([a,b,c]){
    const u=a*Math.cos(angle)-b*Math.sin(angle),v=a*Math.sin(angle)+b*Math.cos(angle)
    return [x+u*scale,y+(v*Math.sin(elev)-c*Math.cos(elev))*scale,v*Math.cos(elev)+c*Math.sin(elev)]
  }
  function ball(point,r,color){
    const [xx,yy,z]=project(point)
    objects.push([z,()=>marble(xx,yy,r*scale,color,z)])
  }
  function rod(a,b,r,color){
    const p=project(a),q=project(b)
    objects.push([Math.min(p[2],q[2])-.02,()=>{
      const gap=Math.min(.34,1.0*r*scale/Math.hypot(p[0]-q[0],p[1]-q[1]))
      const u=[0,1].map(i=>p[i]+gap*(q[i]-p[i])),v=[0,1].map(i=>q[i]+gap*(p[i]-q[i]))
      ctx.lineCap='round'
      line(u,v,tint(color,.46),2*r*scale)
      line(u,v,tint(color,.93),1.5*r*scale)
      line(u,v,tint(color,1.4),.5*r*scale)
    }])
  }
  function draw(){objects.sort((a,b)=>a[0]-b[0]).forEach(o=>o[1]())}
  return {ball,rod,draw,project}
}
const offset=(p,q)=>p.map((v,i)=>v-q[i])
const mag=p=>Math.hypot(...p)
const dark='#091723', pale='#eff7ff', grey='#a7bfd0'
start(1800,582,dark)
const names=['Liquid water','FCC crystal','Bead chains','Confined fluid']
const desc=['216 molecules','864 lattice sites','36 linear chains','180 particles']
const tags=['O–O distribution','Shell structure','Radius of gyration','Number density']
const data=[W,F,C,S]
for(let i=0;i<4;i++){
  const l=i*450,x=l+225,y=262,c=colors[i]
  const halo=ctx.createRadialGradient(x,y,0,x,y,227)
  halo.addColorStop(0,c+'2a');halo.addColorStop(1,c+'00')
  disk(x,y,227,halo)
  if(i)line([l,42],[l,537],'#29404e',1.6)
  label(l+35,49,'0'+(i+1),26,c,true,'left',true)
  label(l+93,48,names[i],35,pale,true)
  label(l+94,89,desc[i],24,grey)
  if(i===0){
    const g=scene(x,y+2,23,.56,.29)
    for(let k=0;k<water.length;k+=3){
      const [o,h,j]=water.slice(k,k+3).map(p=>offset(p,[9.32,9.32,9.32]))
      if(mag(o)>5.83) continue
      g.ball(o,.83,c)
      for(let a of [h,j]){g.rod(o,a,.26,'#c9f9ff');g.ball(a,.48,'#f6fbff')}
    }
    g.draw()
  }
  if(i===1){
    const g=scene(x,y+2,17.5,.32,.18)
    const pts=crystal.map(p=>offset(p,[16.2,16.2,16.2])).filter(p=>mag(p)<8.05)
    const mid=pts.slice().sort((a,b)=>mag(a)-mag(b))[0]
    for(let p of pts){
      const d=mag(offset(p,mid))
      const q=g.project(p),m=g.project(mid)
      if(d>4.6 && q[2]>m[2] && Math.hypot(q[0]-m[0],q[1]-m[1])<45)continue
      if(d>0 && d<4.6)g.rod(p,mid,.18,'#8cbaff')
      g.ball(p,d===0?1.43:d<4.6?1.25:1.06,d===0?'#ffd084':d<4.6?'#a8ddff':'#508cdf')
    }
    g.draw()
  }
  if(i===2){
    const g=scene(x,y+8,16,-.31,.77)
    for(const [idx,h] of [ [0,'#ffad47'],[1,'#ffdb84'],[2,'#ff8358'] ]){
      const id=[14,24,36][idx], pts=chains.slice(6*(id-1),6*id)
      const mid=[0,1,2].map(j=>pts.reduce((s,p)=>s+p[j]/6,0))
      const group=pts.map(p=>offset(p,mid).map((v,k)=>k===2?v+(1-idx)*6.4:v))
      group.forEach((p,k)=>{g.ball(p,1.13,h);if(k)g.rod(group[k-1],p,.46,h)})
    }
    g.draw()
  }
  if(i===3){
    const g=scene(x,y+3,10.1,.33,.145)
    function wall(z){
      const poly=[[-12.6,-12.6,z],[12.6,-12.6,z],[12.6,12.6,z],[-12.6,12.6,z]].map(g.project)
      ctx.beginPath();poly.forEach(([a,b])=>ctx.lineTo(a,b));ctx.closePath()
      ctx.fillStyle='#b479ff37';ctx.fill();ctx.strokeStyle='#bf95f4';ctx.lineWidth=2;ctx.stroke()
    }
    wall(-12)
    slit.forEach((p,k)=>{
      const q=p.map((v,j)=>j<2?v-25.2*Math.floor(v/25.2)-12.6:v-12)
      g.ball(q,k===2?1.36:.98,k===2?'#ffad53':Math.abs(q[2])>7?'#e9c3ff':'#a781df')
    })
    g.draw();wall(12)
  }
  const series=data[i],max=Math.max(...series.map(p=>p[1])),min=i===2?Math.min(...series.map(p=>p[1])):0
  const points=series.map(([t,v])=>[l+43+364*t/series.at(-1)[0],498-58*(v-min)/(max-min)])
  ctx.beginPath();points.forEach(p=>ctx.lineTo(...p));ctx.strokeStyle=c;ctx.lineWidth=3.5;ctx.lineJoin='round';ctx.stroke()
  ctx.lineTo(l+407,502);ctx.lineTo(l+43,502);ctx.closePath()
  const fill=ctx.createLinearGradient(0,440,0,503)
  fill.addColorStop(0,c+'55');fill.addColorStop(1,c+'05');ctx.fillStyle=fill;ctx.fill()
  label(x,538,tags[i],25,c,false,'center')
}
save('models')


start(1800,1130,'#ffffff')
const ink='#152d42', slate='#526878', rule='#d2dfe5'
line([900,38],[900,1092],rule,2)
line([42,565],[1758,565],rule,2)
const panelTitles=['Oxygen neighbours','Crystal coordination','Chain relaxation','Layering at the walls']
const yTitles=['O–O  g(r)','g(r)','Mean Rg  (Å)','Number density  (nm⁻³)']
const xTitles=['Distance  (Å)','Distance  (Å)','Time  (ps)','Height above lower wall  (Å)']
const limits=[[0,10,0,3.5,2,1],[0,16,0,6,4,2],[0,4,5.6,6.6,1,.2],[0,24,0,28,4,7]]
const peak=points=>points.reduce((a,b)=>a[1]>b[1]?a:b)
const CN=rows('crystal/rdf.csv').find(p=>Math.abs(p[1]-4.6)<1e-5)[4]
const Sleft=peak(S.filter(p=>p[0]<12))
const descs=[
  'O–O peak at '+peak(W)[0].toFixed(2)+' Å   ·   101 frames',
  CN.toFixed(2)+' neighbours within 4.6 Å   ·   21 frames',
  C[0][1].toFixed(2)+' to '+C.at(-1)[1].toFixed(2)+' Å   ·   36 chains',
  'First peak at '+Sleft[0].toFixed(2)+' Å   ·   400 intervals'
]
for(let i=0;i<4;i++){
  const a=i%2*900,b=Math.floor(i/2)*565, color=inks[i]
  const left=a+110, right=a+836, top=b+194, bottom=b+455
  const [xmin,xmax,ymin,ymax,dx,dy]=limits[i]
  const X=v=>left+(right-left)*(v-xmin)/(xmax-xmin)
  const Y=v=>bottom-(bottom-top)*(v-ymin)/(ymax-ymin)
  const points=data[i].filter(p=>p[0]<=xmax)
  label(a+46,b+57,'ABCD'[i],39,color,true)
  label(a+110,b+57,panelTitles[i],37,ink,true)
  label(a+110,b+105,descs[i],26,slate)
  label(left,b+157,yTitles[i],24,color,true)
  for(let v=ymin;v<=ymax+.0001;v+=dy){
    line([left,Y(v)],[right,Y(v)],rule,1.6)
    label(left-16,Y(v),Number(v.toFixed(2)),23,slate,false,'right')
  }
  for(let v=xmin;v<=xmax;v+=dx){
    line([X(v),bottom],[X(v),bottom+8],slate,1.8)
    label(X(v),bottom+30,v,23,slate,false,'center')
  }
  line([left,top],[left,bottom],slate,1.7)
  line([left,bottom],[right,bottom],slate,1.7)
  label((left+right)/2,bottom+72,xTitles[i],24,ink,false,'center')
  if(i===1){
    ctx.fillStyle=color+'10';ctx.fillRect(left,top,X(4.6)-left,bottom-top)
    ctx.setLineDash([7,7]);line([X(4.6),top],[X(4.6),bottom],color,2);ctx.setLineDash([])
    label(X(4.6)+12,top+16,'4.6 Å',22,color,true)
  }
  if(i===0){
    ctx.setLineDash([7,7]);line([left,Y(1)],[right,Y(1)],slate,1.5);ctx.setLineDash([])
  }
  ctx.beginPath()
  if(i===3){
    points.forEach(([x,y])=>{ctx.lineTo(X(x-.25),Y(y));ctx.lineTo(X(x+.25),Y(y))})
  }else points.forEach(([x,y])=>ctx.lineTo(X(x),Y(y)))
  ctx.lineJoin='round';ctx.lineWidth=4.5;ctx.strokeStyle=color;ctx.stroke()
  ctx.lineTo(X(points.at(-1)[0]),bottom);ctx.lineTo(X(points[0][0]),bottom);ctx.closePath()
  const wash=ctx.createLinearGradient(0,top,0,bottom)
  wash.addColorStop(0,color+'45');wash.addColorStop(1,color+'05')
  ctx.fillStyle=wash;ctx.fill()
  for(let [x,y] of i===2?[C[0],C.at(-1)]:i===3?[Sleft,peak(S.filter(p=>p[0]>12))]:[peak(points)]){
    disk(X(x),Y(y),9,'white');disk(X(x),Y(y),6.2,color)
  }
}
save('observables')
