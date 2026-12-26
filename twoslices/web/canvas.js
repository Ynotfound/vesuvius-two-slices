const $=id=>document.getElementById(id);
const unpack=value=>Uint8Array.from(atob(value),c=>c.charCodeAt(0));
const clamp=(x,n)=>Math.max(0,Math.min(n-1,Math.round(x)));
const image=unpack(data.image), axisX=data.axis==='x';
const xy=(u,d)=>axisX?[d,u]:[u,d];
const mint='#74f1c5', gold='#ffb95c', coral='#ff8475';
function paint(id,w,h,sample){
  const canvas=$(id);
  const scale=Math.max(1,Math.min(6,Math.ceil(950/Math.max(w,h))));
  canvas.width=w*scale;
  canvas.height=h*scale;
  canvas.style.width=(w>=h?'100%':'auto');
  canvas.style.height=(h>w?'100%':'auto');
  const buffer=document.createElement('canvas');
  buffer.width=w;buffer.height=h;
  const stage=buffer.getContext('2d'),frame=stage.createImageData(w,h);
  for(let y=0;y<h;y++)for(let x=0;x<w;x++){
    const v=sample(x,y),offset=4*(y*w+x);
    if(typeof v==='number'){
      frame.data[offset]=frame.data[offset+1]=frame.data[offset+2]=v;
    }else{
      for(let k=0;k<3;k++)frame.data[offset+k]=v[k];
    }
    frame.data[offset+3]=255;
  }
  stage.putImageData(frame,0,0);
  const ctx=canvas.getContext('2d');
  ctx.scale(scale,scale);ctx.drawImage(buffer,0,0);
  ctx.translate(.5,.5);
  const pixel=Math.max(w,h)/410;
  function path(points,color,width=1.6,dashed=false){
    if(!points.length)return;
    ctx.beginPath();
    for(const [x,y] of points)ctx.lineTo(x,y);
    ctx.lineJoin=ctx.lineCap='round';
    ctx.strokeStyle=color;ctx.lineWidth=width*pixel;
    ctx.setLineDash(dashed?[5*pixel,5*pixel]:[]);
    ctx.stroke();ctx.setLineDash([]);
  }
  function dot(p,color,size=4.8){
    ctx.beginPath();ctx.arc(p[0],p[1],pixel*size,0,2*Math.PI);
    ctx.strokeStyle='#09241d';ctx.lineWidth=1.1*pixel;
    ctx.fillStyle=color;ctx.fill();ctx.stroke();
  }
  return {path,dot};
}
function where(event,w,h){
  const rect=event.currentTarget.getBoundingClientRect();
  return [clamp((event.clientX-rect.left)*w/rect.width-.5,w),
          clamp((event.clientY-rect.top)*h/rect.height-.5,h)];
}
function connect(id,respond){
  const el=$(id);
  el.onpointerdown=e=>{
    e.preventDefault();
    if(e.button!==0)return;
    el.setPointerCapture(e.pointerId);respond(e);
  };
  el.onpointermove=e=>{if(el.hasPointerCapture(e.pointerId))respond(e);};
}
