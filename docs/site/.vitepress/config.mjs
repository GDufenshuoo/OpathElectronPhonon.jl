import { defineConfig } from 'vitepress'

function locale(zh) {
  const path = zh ? '/elph/zh/' : '/elph/en/'
  const link = (slug, cn, en) => ({ text: zh ? cn : en, link: path + slug })
  return {
    lang: zh ? 'zh-CN' : 'en',
    themeConfig: {
      nav: [link('', '电子与声子', 'Electrons and phonons'), link('reference/api/', '接口', 'API')],
      sidebar: [
        link('getting_started/', '单格点极化子与双极化子', 'One-site polarons and bipolarons'),
        link('guide/fields/', '迟滞场与固定粒子数', 'Retarded fields and fixed spin counts'),
        link('guide/dimer/', '双格点的能量与配对', 'Energy and pairing on two sites'),
        link('guide/multiband/', '多带配对关联', 'Multiband pair correlations'),
        link('reference/validation/', '声子截断与采样误差', 'Phonon cutoff and sampling error'),
        link('reference/api/', 'API 参考', 'API reference')
      ]
    }
  }
}

export default defineConfig({
  title: 'OpathElectronPhonon.jl',
  markdown: { math: true },
  locales: {
    root: { ...locale(true) },
    'elph/en': { ...locale(false) }
  },
  themeConfig: { search: { provider: 'local' } }
})
