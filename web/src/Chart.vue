<script setup lang="ts">
import CanvasScene from './CanvasScene.vue'
import {ref,watch,onMounted,onBeforeUnmount} from 'vue'
const props=defineProps<{traces:any[],layout?:any,label:string}>(),emit=defineEmits<{pick:[any]}>()
const el=ref<HTMLElement>(),error=ref(''),software=ref(false);let P:any,serial=0,dead=false,ro:ResizeObserver
async function render(){let n=++serial
 try{if(props.traces.some(t=>t.type==='scatter3d')&&!hasGL()){if(P&&el.value)P.purge(el.value);error.value='';software.value=true;return}
 software.value=false;P=(await import('plotly.js-gl3d-dist-min')).default;if(dead||n!==serial||!el.value)return
 const target=el.value as any
 error.value='';await P.react(target,props.traces,{autosize:true,paper_bgcolor:'rgba(0,0,0,0)',plot_bgcolor:'rgba(0,0,0,0)',font:{family:'system-ui',color:'#b5c3d6'},margin:{l:30,r:18,t:12,b:38},showlegend:false,hoverlabel:{bgcolor:'#192635',font:{color:'#fff'}},...props.layout},{responsive:true,displaylogo:false,scrollZoom:true,modeBarButtonsToRemove:['sendDataToCloud','select2d','lasso2d']})
 if(dead){P.purge(target);return}target.removeAllListeners?.('plotly_click');target.on('plotly_click',(e:any)=>emit('pick',e.points?.[0]?.customdata))
 }catch(e){if(dead||n!==serial)return;if(props.traces.some(t=>t.type==='scatter3d')){if(P&&el.value)P.purge(el.value);software.value=true;error.value='';return}error.value='Plot unavailable. Use the table view. '+String(e).slice(0,90)}}
let gl:boolean|undefined
function hasGL(){if(gl!==undefined)return gl;const c=document.createElement('canvas'),g=c.getContext('webgl2')||c.getContext('webgl');gl=!!g;g?.getExtension('WEBGL_lose_context')?.loseContext();return gl}
onMounted(()=>{render();ro=new ResizeObserver(()=>{if(P&&el.value&&(el.value as any)._fullLayout)P.Plots.resize(el.value).catch(()=>{})});ro.observe(el.value!)})
watch(()=>[props.traces,props.layout],render,{flush:'post'})
onBeforeUnmount(()=>{dead=true;ro?.disconnect();if(el.value&&P)P.purge(el.value)})
</script>
<template><div class="plotwrap"><CanvasScene v-if="software" :traces="traces" :label="label" :revision="layout?.uirevision" @pick="v=>emit('pick',v)"/><div v-show="!software" class="chart" ref="el" role="img" :aria-label="label"></div><div v-if="error" class="ploterr" role="alert">{{error}}</div></div></template>
