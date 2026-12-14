import {ref,onMounted,onUnmounted,watch,computed,shallowRef} from 'vue'
export type Cohort={code:string,name:string,n:number,normal:number,color:string}
export type Sample=[string,number,number]
export type Edge=[string,string,string,string,string[],string[],number|null,string[],boolean|null]
const cache=new Map<string,Promise<any>>()
export function data<T=any>(key:string):Promise<T>{
 if(!cache.has(key))cache.set(key,fetch('./data/'+key+'.json').then(r=>{if(!r.ok)throw Error('Missing dataset: '+key);return r.json()}).catch(e=>{cache.delete(key);throw e}))
 return cache.get(key)!
}
export function resource<T>(loader:()=>Promise<T>,source?:()=>unknown){
 const result=shallowRef<T>(),error=ref(''),busy=ref(true);let seq=0
 async function load(){const n=++seq;busy.value=true;result.value=undefined;error.value='';try{const v=await loader();if(n===seq)result.value=v}catch(e){if(n===seq)error.value=String(e)}finally{if(n===seq)busy.value=false}}
 if(source)watch(source,load,{immediate:true});else onMounted(load)
 onUnmounted(()=>{seq++});return {result,error,busy,load}
}
export const hash=ref(location.hash.slice(1)||'overview')
addEventListener('hashchange',()=>hash.value=location.hash.slice(1)||'overview')
export const page=computed(()=>hash.value.split('?')[0])
export function params(){return new URLSearchParams(hash.value.split('?')[1]||'')}
export function link(page:string,parts:Record<string,string>={}){const p=new URLSearchParams(Object.entries(parts).filter(([,v])=>v));return '#'+page+(p.size?'?'+p:'')}
export function csv(name:string,header:string[],rows:any[][]){
 const cell=(x:any)=>'"'+String(x??'').replaceAll('"','""')+'"';const str=[header,...rows].map(r=>r.map(cell).join(',')).join('\r\n')
 const u=URL.createObjectURL(new Blob([str],{type:'text/csv;charset=utf-8'}));let a=document.createElement('a');a.href=u;a.download=name+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)
}
export const fmt=(n:number)=>n.toLocaleString('en-US')
export const pct=(n:number)=>(n*100).toFixed(2)+'%'
