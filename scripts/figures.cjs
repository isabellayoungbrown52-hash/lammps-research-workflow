// Optional plots. Run after scripts/analyze.py. Requires Node and @napi-rs/canvas.
const fs = require('node:fs'), path = require('node:path'), zlib = require('node:zlib')
const {createCanvas, GlobalFonts} = require('@napi-rs/canvas')
const root = path.resolve(__dirname, '..')
if(process.env.MD_FONT) GlobalFonts.registerFromPath(process.env.MD_FONT, 'LabSC')
const canvas = createCanvas(1440,810), c = canvas.getContext('2d')
const ink='#102e3c', teal='#05766f', gold='#ba440f', gray='#4a6571', line='#c9d9d8', paper='#f5f7f4', light='#daefea', cream='#ffebda', white='#ffffff'
const font='"Segoe UI", "LabSC", "Microsoft YaHei", "Noto Sans CJK SC", sans-serif'
function t(x,y,s,n=25,color=ink,b=0,align='left',w=1500){
  c.font=(b?'bold ':'')+n+'px '+font
  c.textBaseline='middle'; c.textAlign=align; c.fillStyle=color
  c.fillText(String(s),x,y,w)
}
function box(x,y,w,h,fill,r=0){
  c.beginPath();c.roundRect(x,y,w,h,r);c.fillStyle=fill;c.fill()
}
function curve(points,color=ink,w=2,dash=[]){
  c.beginPath(); c.setLineDash(dash); c.strokeStyle=color;c.lineWidth=w
  c.lineJoin='round'; c.lineCap='round'
  points.forEach(([x,y],i)=>i?c.lineTo(x,y):c.moveTo(x,y))
  c.stroke();c.setLineDash([])
}
function dot(x,y,r,color){c.beginPath();c.arc(x,y,r,0,Math.PI*2);c.fillStyle=color;c.fill()}
const rows=zlib.gunzipSync(fs.readFileSync(path.join(root,'examples','slit.dump.gz'))).toString().trim().split(/\r?\n/)
const frames=[], h=[]
for(let n=0;n<rows.length;n+=189){
  const f=rows.slice(n+9,n+189).map(l=>l.split(/\s+/).map(Number))
  h.push(f.find(a=>a[0]===3)[4]);frames.push(f.sort((a,b)=>b[3]-a[3]))
}
function header(tag,title,micro){
  box(0,0,1440,810,paper)
  box(56,38,14,21,teal,3)
  t(85,48,'INTERFACIAL MD    /    '+tag,22,teal,1)
  t(1384,48,micro,23,gray,0,'right')
  t(54,113,title,48,ink,1)
}
function footer(str){box(0,700,1440,110,ink);t(720,754,str,31,white,1,'center',1330)}
function particles(k,x=90,y=200,s=17){
  const W=25.2*s,H=24*s
  box(x,y,W,H,'#e5eff0',4)
  box(x,y+H-4.5*s,W,4.5*s,'#fce8d6')
  c.save();c.beginPath();c.rect(x,y,W,H);c.clip()
  const loc=a=>[x+s*((a[2]%25.2+25.2)%25.2),y+s*(24-a[4])]
  for(const a of frames[k]){
    if(a[0]===3) continue
    const [px,py]=loc(a),depth=Math.max(0,Math.min(1,1-a[3]/25.2))
    const r=s*.88, g=c.createRadialGradient(px-r*.32,py-r*.4,0,px,py,r)
    g.addColorStop(0,'#f4ffff');g.addColorStop(.38,'#8abfc5');g.addColorStop(1,'#1e5468')
    c.globalAlpha=.24+.68*depth;dot(px,py,r,g)
  }
  c.restore()
  for(const z of [0,24]) box(x,y+(24-z)*s-4,W,8,ink,3)
  for(const z of [4.5,6,10]){
    let a=y+H-z*s
    curve([[x,a],[x+W,a]],z==4.5?gold:ink,1.8,[6,5])
  }
  const [px,py]=loc(frames[k].find(a=>a[0]===3))
  dot(px,py,s*1.35,white);dot(px,py,s*1.18,'#f66c25');dot(px,py,s*.84,'#bd3f04')
  t(px,py-1,'3',s*1.2,white,1,'center')
}
function trace(k=400){
  const X=i=>670+i*1.676, Y=z=>523-z*21.5
  box(X(0),Y(4.5),670.4,4.5*21.5,cream)
  box(X(0),Y(6),670.4,1.5*21.5,'#f1f3ef')
  for(const z of [0,4.5,6,10,14]){
    const col=z===4.5?gold:z===6?teal:z===10?ink:gray
    t(652,Y(z),z,22,col,1,'right')
    curve([[670,Y(z)],[X(400),Y(z)]],z===0?ink:col,1.5,z?[5,6]:[])
  }
  for(const i of [0,100,200,300,400])t(X(i),548,i/20,21,gray,0,'center')
  curve(h.slice(0,k+1).map((v,i)=>[X(i),Y(v)]),ink,4)
  for(const [idx,col] of [[16,teal],[90,gold],[210,gold],[352,teal]]){
    if(idx<=k){dot(X(idx),Y(h[idx]),10,white);dot(X(idx),Y(h[idx]),7,col)}
  }
  dot(X(k),Y(h[k]),8,'#ff772c')
  t(671,187,'距下壁高度  h / Å',22,gray,1)
  t(1342,187,'时间  t / ps',22,gray,1,'right')

  if(k>16)box(X(16),595,X(Math.min(352,k))-X(16),10,teal,5)
  t(670,639,'界面访问   '+(k<16?'未开始':k<352?'进行中':'16.80 ps'),24,teal,1)
  t(1343,639,'核心层离开   '+((k>=90)+(k>=210))+' 次',24,gold,1,'right')
}
function track(k=400,title='同一条轨迹，两次离开，一次界面访问'){
  header('01    TRAJECTORY',title,'教学模拟    /    '+(k*.05).toFixed(2)+' ps')
  box(52,160,506,514,white,18);box(578,160,808,514,white,18)
  particles(k)
  t(305,642,'三号粒子   ·   x–z 投影',22,ink,1,'center')
  trace(k)
  footer('离开核心层看 4.5 → 6 Å，界面访问看 6 → 10 Å。')
}
function axes(x,y,w,ht,xs,ys,xmax,ymax,title,unit){
  const X=a=>x+a*w/xmax, Y=b=>y+ht-b*ht/ymax
  t(x,y-40,title,24,ink,1)
  for(const val of ys){t(x-16,Y(val),val,21,gray,0,'right');curve([[x,Y(val)],[x+w,Y(val)]],line,1)}
  for(const val of xs)t(X(val),y+ht+27,val,21,gray,0,'center')
  curve([[x,y],[x,y+ht],[x+w,y+ht]],ink,2)
  t(x+w,y+ht+67,unit,22,gray,0,'right')
  return [X,Y]
}
function density(values){
  header('02    OCCUPANCY','先数位置，再数离开','全体 180 个粒子    /    下壁')
  box(52,160,802,510,white,18)
  let [X,Y]=axes(151,242,660,332,[0,4,8,12,16,20,24],[0,5,10,15,20,25,30],24,30,'数密度  /  nm⁻³','距下壁高度  /  Å')
  for(const [a,b,n,r] of values)box(X(a)+1,Y(r*1000),X(b)-X(a)-2,Y(0)-Y(r*1000),a<4.5?gold:teal,1)
  box(876,160,510,510,ink,18)
  t(918,214,'核心层内累计时间',26,'#a6dcd6',1)
  t(918,300,'465.40',65,white,1);t(1160,307,'粒子·ps',28,white)
  t(918,372,'9,308 个区间 × 0.05 ps',27,white)
  curve([[918,420],[1340,420]],'#44626e')
  t(918,467,'47 次离开 ÷ 465.4 × 100',26,'#ffc099',1)
  t(918,555,'10.10',66,'#ffc099',1)
  t(918,621,'次 / (100 粒子·ps)',25,white)
  footer('橙色柱表示 h < 4.5 Å。计算暴露时间时，每个区间看左端点。')
}
function km(values){
  header('03    RESIDENCE','录像结束时，它还没离开','只纳入看得到起点的访问')
  box(52,160,804,510,white,18)
  const [X,Y]=axes(145,253,652,307,[0,5,10,15,20],[0,.25,.5,.75,1],20,1,'仍在访问的比例  S(t)','访问时长  /  ps')
  let pts=[[X(0),Y(1)]],s=1,last=0,marks=[]
  for(const [time,risk,d,loss,surv] of values){
    if(last<10)box(X(last),Y(s),X(Math.min(time,10))-X(last),Y(0)-Y(s),light)
    pts.push([X(time),Y(s)],[X(time),Y(surv)])
    if(loss)marks.push([X(time),Y(surv)])
    last=time;s=surv
  }
  curve(pts,teal,4)
  for(const [x,y] of marks)curve([[x,y-7],[x,y+7]],gold,2.4)
  curve([[X(10),Y(1)],[X(10),Y(0)]],gray,2,[7,7])
  t(185,453,'8.84 ps',38,teal,1);t(185,503,'前 10 ps 的曲线下面积',21,teal,1,undefined,259)
  box(879,160,507,510,white,18)
  t(915,221,'50 次访问',36,ink,1)
  box(915,273,430,20,cream,8);box(915,273,430*18/50,20,teal,8)
  for(const [y,color,label,desc] of [[350,teal,'18 次观察到离开','在该时刻下调曲线'],[474,gold,'32 次右删失','短竖线表示观察在此结束']]){
    t(915,y,label,30,color,1);t(915,y+48,desc,23,gray)
  }
  t(915,616,'另有 29 次起点未知，未纳入。',23,gray)
  footer('没有观察到离开的访问，在最后一次被看到之前仍然提供信息。')
}
function bridge(){
  header('04    WATER BRIDGES','水桥再次出现，参与的水换了吗？','独立构造的氢键图    /    非模拟轨迹')
  const points=[[['S',0],['W7',1.5],['T',3]],[['S',0],['T',3]],[['S',0],['W9',1],['W4',2],['T',3]]]
  for(let i=0;i<3;i++){
    let a=54+i*451,px=a+216
    box(a,169,430,474,white,18)
    t(px,219,'第 '+i+' 帧',25,gray,1,'center')
    if(i!==1)curve([[px,309],[px,539]],teal,4,[6,9])
    for(const [name,idx] of points[i]){
      let y=300+idx*78,color=name==='S'?ink:name==='T'?gray:name==='W7'?gold:teal
      if(name==='T')box(px-86,y-18,172,40,color,8)
      else dot(px,y,31,color)
      t(px,y,name==='S'?'离子':name==='T'?'表面':name,21,white,1,'center')
    }
    t(px,596,['一条单水桥','未发现短连接','一条双水桥'][i],25,ink,1,'center')
  }
  footer('第 0 和第 2 帧都有水桥，水的编号没有交集。第 1 帧中连接断开。')
}
function potential(){
  header('00    FORCES','从势能的斜率读出力的方向','未截断的 12–6 势    /    约化单位')
  box(52,160,846,508,white,18)
  const [X,V]=axes(143,252,699,311,[],[],1.65,3,'粒子对势能  U / ε','粒子间距  r / σ')
  const xx=a=>X(a-.85),Y=b=>V(b+1.25)

  for(const val of [-1,0,1]){t(122,Y(val),val,22,gray,0,'right');curve([[143,Y(val)],[842,Y(val)]],val===0?ink:line,1.5)}
  for(const a of [1,1.5,2,2.5])t(xx(a),589,a,21,gray,0,'center')
  const u=r=>4*(r**-12-r**-6),r0=2**(1/6)
  curve(Array.from({length:1561},(_,i)=>.94+i/1000).filter(r=>u(r)<=1.75).map(r=>[xx(r),Y(u(r))]),teal,5)
  dot(xx(r0),Y(-1),9,gold);t(xx(r0)+24,Y(-1)+1,'最低点  1.122 σ',24,gold,1)
  dot(xx(1),Y(0),7,ink);t(xx(1)+20,Y(0)-26,'过零点  σ',24,ink,1)
  box(920,160,465,508,ink,18)
  t(958,232,'Fᵣ = −dU / dr',45,white,1)
  t(958,321,'靠得太近',30,'#ffc099',1);t(958,369,'斜率为负，径向力推开粒子。',23,white)
  t(958,462,'越过最低点',30,'#9ae4da',1);t(958,510,'斜率为正，径向力拉近粒子。',23,white)
  t(958,603,'远处的相互作用逐渐减弱。',23,white)
  footer('势能最低处的力为零，粒子仍可能有速度。')
}
function load(p){return fs.readFileSync(p,'utf8').trim().split(/\r?\n/).slice(1).map(s=>s.split(',').map(Number))}
if(require.main===module){
  const folder=process.argv[2]||'results', out=process.argv[3]||'plots'
  const s=JSON.parse(fs.readFileSync(path.join(folder,'summary.json'),'utf8'))
  if(s.input_sha256!=='27d129c9e7b64aaf30180abe223543123ec797b2f1ce88749cf5f50855a4995a' ||
    s.side!=='lower'||s.core_A!==4.5||s.far_A!==10||s.exit_A!==6||s.tau_ps!==10||
    s.rate_start_ps!==0||s.dt_fs!==2||s.bin_A!==0.5||s.plane_A!==0||s.escapes!==47||Math.abs(s.rmst_ps-8.83995211)>1e-6)
    throw Error('These annotated figures are specific to the bundled default example.')
  fs.mkdirSync(out)
  for(const [name,draw] of Object.entries({trajectory:track,density:()=>density(load(path.join(folder,'density.csv'))),survival:()=>km(load(path.join(folder,'km.csv'))),water:bridge,potential})){
    draw();fs.writeFileSync(path.join(out,name+'.png'),canvas.toBuffer('image/png'))
  }
}
module.exports={canvas,c,track,density,km,bridge,footer,load,t,box,ink,teal,white,gray,gold,curve,particles}
