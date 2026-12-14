<script setup lang="ts">
import {computed,ref} from 'vue'
import {data,resource,type Cohort} from './store'
const {result,error}=resource(async()=>({points:await data<number[][]>('preview'),cohorts:await data<Cohort[]>('cohorts')}))
const angle=ref(.3),tilt=ref(.15),drag=ref(false)
const points=computed(()=>{if(!result.value)return [];const a=angle.value,t=tilt.value
 return result.value.points.map(([x,y,z,h])=>{const u=x*Math.cos(a)-z*Math.sin(a),v=x*Math.sin(a)+z*Math.cos(a);return [290+u*204,159+(y*Math.cos(t)-v*Math.sin(t))*134,(v*Math.cos(t)+y*Math.sin(t)),h]}).sort((a,b)=>a[2]-b[2])})
function move(e:PointerEvent){if(drag.value){angle.value+=e.movementX*.009;tilt.value+=e.movementY*.009}}
</script>
<template><div class="hero-scene"><svg viewBox="0 0 580 320" role="img" aria-label="Rotatable preview of real UMAP sample coordinates" @pointerdown="(e:any)=>{drag=true;e.target.setPointerCapture(e.pointerId)}" @pointermove="move" @pointerup="drag=false" @pointercancel="drag=false"><defs><pattern id="grid" width="21" height="21" patternUnits="userSpaceOnUse"><circle cx="1" cy="1" r=".65" fill="#7891ab" opacity=".34"/></pattern></defs><rect width="580" height="320" fill="url(#grid)"/><g stroke="#486474" opacity=".36" fill="none"><ellipse cx="288" cy="163" rx="215" ry="91" transform="rotate(-16 288 163)" stroke-dasharray="2 8"/><path d="M75 233l420-130M288 33v249" stroke-dasharray="2 10"/></g><circle v-for="(p,i) in points" :key="i" :cx="p[0]" :cy="p[1]" :r="1.25+(p[2]+1)*.52" :fill="result?.cohorts[p[3]]?.color" :opacity=".68+.2*p[2]"/></svg><span class="scene-label"><b>UMAP / 3D</b> · sampled view · drag to rotate</span><span v-if="error" class="ploterr">Preview unavailable</span></div></template>
