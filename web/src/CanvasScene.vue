<script setup lang="ts">
import {ref,onMounted,onBeforeUnmount,watch} from 'vue'
const props=defineProps<{traces:any[],label:string,revision:any}>(),emit=defineEmits<{pick:[any]}>()
const el=ref<HTMLCanvasElement>(),tip=ref(''),camera=ref(''),rx0=.32,ry0=-.22
let rx=rx0,ry=ry0,zoom=1,panX=0,panY=0,lastX=0,lastY=0,moved=0,down=false,pan=false,raf=0,ro:ResizeObserver
type P={x:number,y:number,z:number,color:string,size:number,id:any,label:string}
let points:P[]=[],lines:number[][][]=[],projected:{x:number,y:number,z:number,p:P}[]=[],center=[0,0,0],scale=1
function prep(){points=[];lines=[];for(const t of props.traces){if(t.mode==='lines'){for(let i=0;i<t.x.length;i+=3)lines.push([[t.x[i],t.y[i],t.z[i]],[t.x[i+1],t.y[i+1],t.z[i+1]]]);continue}
 for(let i=0;i<t.x.length;i++)points.push({x:t.x[i],y:t.y[i],z:t.z[i],color:Array.isArray(t.marker.color)?t.marker.color[i]:t.marker.color,size:Array.isArray(t.marker.size)?t.marker.size[i]*.72:2.1,id:t.customdata[i],label:(t.hovertext||t.text)[i]})}
 if(points.length){let ranges=['x','y','z'].map(k=>{const a=points.map(p=>p[k as 'x'|'y'|'z']);return [Math.min(...a),Math.max(...a)]});center=ranges.map(([l,h])=>(l+h)/2);scale=Math.max(.000001,...ranges.map(([l,h])=>h-l))}
 tip.value='';queue()}
function queue(){if(!raf)raf=requestAnimationFrame(draw)}
function draw(){raf=0;const c=el.value;if(!c)return;const ctx=c.getContext('2d');if(!ctx)return
 const w=c.clientWidth,h=c.clientHeight,dpr=Math.min(devicePixelRatio||1,2);c.width=Math.round(w*dpr);c.height=Math.round(h*dpr);ctx.scale(dpr,dpr);ctx.clearRect(0,0,w,h)
 const cs=Math.cos(rx),ss=Math.sin(rx),ct=Math.cos(ry),st=Math.sin(ry),size=Math.min(w,h)*.79*zoom/scale
 const project=(x:number,y:number,z:number)=>{x-=center[0];y-=center[1];z-=center[2];const u=x*cs+z*ss,v=-x*ss+z*cs;return [w/2+panX+size*u,h/2+panY-size*(y*ct-v*st),v*ct+y*st]}
 ctx.strokeStyle='#456274';ctx.lineWidth=1;ctx.beginPath()
 for(const [a,b] of lines){const start=project(a[0],a[1],a[2]),end=project(b[0],b[1],b[2]);ctx.moveTo(start[0],start[1]);ctx.lineTo(end[0],end[1])}ctx.stroke()
 projected=points.map(p=>{const [x,y,z]=project(p.x,p.y,p.z);return {x,y,z,p}}).sort((a,b)=>a.z-b.z)
 for(const {x,y,z,p} of projected){ctx.fillStyle=p.color;ctx.globalAlpha=.78;ctx.beginPath();ctx.arc(x,y,Math.max(1,p.size*(1+z/scale*.24)),0,Math.PI*2);ctx.fill()}ctx.globalAlpha=1
 const ax=props.label.includes('Neighborhood')?['x','y','z']:['1','2','3'];ctx.strokeStyle='#657f92';ctx.fillStyle='#bad0df';ctx.font='11px monospace'
 for(let i=0;i<3;i++){let d=[0,0,0];d[i]=scale*.1;let a=project(center[0],center[1],center[2]),b=project(center[0]+d[0],center[1]+d[1],center[2]+d[2]);let dx=(b[0]-a[0])/(zoom||1)*.66,dy=(b[1]-a[1])/(zoom||1)*.66;ctx.beginPath();ctx.moveTo(48,h-44);ctx.lineTo(48+dx,h-44+dy);ctx.stroke();ctx.fillText(ax[i],48+dx,h-44+dy)}
 camera.value='Rotation '+Math.round(rx*180/Math.PI)+'° · '+Math.round(zoom*100)+'%'}
function start(e:PointerEvent){down=true;pan=e.shiftKey;lastX=e.clientX;lastY=e.clientY;moved=0;el.value!.setPointerCapture(e.pointerId)}
function end(e:PointerEvent){down=false;if(moved<4){const p=hit(e);if(p){tip.value=p.label;emit('pick',p.id)}}}
function cancel(){down=false}
function pointer(e:PointerEvent){if(down){let dx=e.clientX-lastX,dy=e.clientY-lastY;moved+=Math.abs(dx)+Math.abs(dy);if(pan){panX+=dx;panY+=dy}else{rx+=dx*.009;ry+=dy*.009};queue()}else{const p=hit(e);tip.value=p?.label||''}lastX=e.clientX;lastY=e.clientY}
function hit(e:PointerEvent){let r=el.value!.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;let best:P|undefined,dist=100;for(const k of projected){let d=(k.x-x)**2+(k.y-y)**2;if(d<=dist){dist=d;best=k.p}}return best}
function reset(){rx=rx0;ry=ry0;zoom=1;panX=0;panY=0;queue()}
function change(f:number){zoom=Math.max(.25,Math.min(8,zoom*f));queue()}
function key(e:KeyboardEvent){const k=e.key;if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','=','-','Home'].includes(k))return;e.preventDefault();if(k==='Home')reset();else if(k==='-'||k==='+'||k==='=')change(k==='-'?.85:1.15);else{rx+=k==='ArrowLeft'?-.12:k==='ArrowRight'?.12:0;ry+=k==='ArrowUp'?-.12:k==='ArrowDown'?.12:0;queue()}}
onMounted(()=>{ro=new ResizeObserver(queue);ro.observe(el.value!);prep()});watch(()=>props.traces,prep);watch(()=>props.revision,reset);onBeforeUnmount(()=>{ro?.disconnect();cancelAnimationFrame(raf)})
</script>
<template><div class="cpuscene"><canvas class="chart" ref="el" tabindex="0" role="img" :aria-label="label+'; use arrow keys to rotate, plus and minus to zoom'" @pointerdown="start" @pointermove="pointer" @pointerup="end" @pointercancel="cancel" @wheel.prevent="e=>change(e.deltaY<0?1.1:.91)" @keydown="key"></canvas><div class="canvasinfo">{{tip||'Drag to rotate · Shift-drag to pan'}}<small>{{camera}}</small></div><div class="canvasbuttons"><button @click="change(1.2)" aria-label="Zoom in">+</button><button @click="change(.83)" aria-label="Zoom out">−</button><button @click="reset">Reset</button></div></div></template>
