// Rebuild with "npm install --no-save vega@5.30.0", then "node figures/plot.cjs".
// An optional module path allows use of an existing Vega installation.
const fs = require('node:fs');
const path = require('node:path');
const vega = require(process.argv[2] || 'vega');
function reducedSymbol(b, r) {
  const k = Math.PI * r;
  let sum = 0;
  for (let m = 1; m <= 28; m++) {
    const ratio = k === 0 ? m : Math.sin(m*k/2)/Math.sin(k/2);
    sum += (-1)**(m+1) * (2*b*m*m-1) * Math.exp(-b*m*m) * ratio**2;
  }
  return sum;
}
const series = [
  ['b = 1.000', 1, '#b64331'], ['b = b_s', 1.0818260871503584, '#334455'],
  ['b = 1.150', 1.15, '#007a71']
];
const spec = {
  width: 440, height: 148, padding: {left: 70, right: 12, top: 12, bottom: 40},
  autosize:'none', background:'#ffffff',
  data: series.map(([name,b])=>({name,values:Array.from({length:181},(_,i)=>{
    const x = i/360; return {x,y:reducedSymbol(b,x)}
  })})),
  scales:[
    {name:'x',type:'linear',domain:[0,0.5],range:'width',nice:false},
    {name:'y',type:'linear',domain:[-0.15,0.29],range:'height',nice:false,zero:false}
  ],
  axes:[
    {orient:'bottom',scale:'x',values:[0,.1,.2,.3,.4,.5],title:'Wave number   k / π',titlePadding:5},
    {orient:'left',scale:'y',values:[-.1,0,.1,.2],title:'Reduced stiffness',titlePadding:8,
      grid:true,gridColor:'#e1e9e8',gridOpacity:1}
  ],
  marks:[
    {type:'rule',encode:{enter:{x:{value:0},x2:{signal:'width'},y:{scale:'y',value:0},
      stroke:{value:'#899396'},strokeDash:{value:[3,3]}}}},
    ...series.map(([name,b,color])=>({type:'line',clip:true,from:{data:name},encode:{enter:{
      x:{scale:'x',field:'x'},y:{scale:'y',field:'y'},stroke:{value:color},strokeWidth:{value:2.2}
    }}}))
  ],
  config:{axis:{labelFont:'Arial',titleFont:'Arial',titleFontWeight:'normal',labelFontSize:10,
    titleFontSize:11,domainColor:'#8d999e',tickColor:'#8d999e',labelColor:'#364853',titleColor:'#253a46'}}
};
async function render() {
 const v = new vega.View(vega.parse(spec),{renderer:'none'});
 const svg = await v.toSVG();
 fs.writeFileSync(path.join(__dirname,'dispersion.svg'),svg);
 v.finalize();
}
render().catch(e=>{console.error(e);process.exitCode=1;});
