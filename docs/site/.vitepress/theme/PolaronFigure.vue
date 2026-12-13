<script setup>
import { computed, ref } from 'vue'
import { useData } from 'vitepress'
const { lang } = useData()
const zh = computed(() => lang.value.startsWith('zh'))
const g = ref(0.7)
const shift = computed(() => g.value**2/1.4)
const energy = n => -0.3*n + (n === 2 ? 0.8 : 0) - n*n*shift.value
const y = e => 53 - 53*e
</script>

<template>
  <figure class="polaron">
    <label>g = {{ g.toFixed(2) }}
      <input type="range" min="0" max="1" step="0.01" v-model.number="g" />
    </label>
    <svg viewBox="0 0 490 257" role="img" :aria-label="zh ? '单格点的电荷扇区能量' : 'One-site energies by charge sector'">
      <path d="M20 53H470" class="zero"/>
      <g v-for="n in [0,1,2]" :key="n" :transform="'translate('+(83+n*162)+' 0)'">
        <line x1="-51" x2="51" :y1="y(energy(n))" :y2="y(energy(n))"/>
        <text :y="y(energy(n))-10">{{ energy(n).toFixed(3) }}</text>
        <text y="234">N = {{ n }}</text>
      </g>
    </svg>
    <output>2E₁ − E₂ − E₀ = {{ (2*shift-0.8).toFixed(3) }}</output>
    <figcaption v-if="zh">固定 ε = −0.3、U = 0.8、ω = 1.4。调节耦合强度，观察两电子能级何时低于两个单电子的总能量。各扇区共用的自由声子项已扣除。</figcaption>
    <figcaption v-else>Fix ε = −0.3, U = 0.8 and ω = 1.4. Vary the coupling to see when the two-electron level falls below twice the single-electron energy. The common free oscillator contribution is subtracted.</figcaption>
  </figure>
</template>

<style scoped>
.polaron { max-width:510px; margin:1.5rem auto; --line:#137566 }
.dark .polaron { --line:#72d4c4 }
label { display:flex; gap:1rem; justify-content:center; align-items:center; font-variant-numeric:tabular-nums }
input { accent-color:var(--line); width:55% }
svg { display:block; width:100%; font:18px Georgia,serif; text-anchor:middle; fill:var(--vp-c-text-1) }
.zero { stroke:var(--vp-c-divider); stroke-dasharray:5 5 }
line { stroke:var(--line); stroke-width:4 }
output { display:block; text-align:center; font-family:var(--vp-font-family-mono); margin-bottom:1rem }
figcaption { color:var(--vp-c-text-2); font-size:.92rem; line-height:1.6 }
</style>
