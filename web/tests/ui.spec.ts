import {test,expect} from '@playwright/test'
test('atlas filtering, tabular fallback, drill-down and deep links',async({page})=>{
 await page.goto('./#atlas?v=Table&c=LUAD&t=Normal');await expect(page.getByText('59 visible samples')).toBeVisible()
 await page.getByRole('button',{name:/^S-/}).first().click();await expect(page.getByText('Selected sample')).toBeVisible()
 await page.getByRole('button',{name:'Reset filters'}).click();await expect(page.getByText('10,438 visible samples')).toBeVisible()
})
test('missing gene, differential count and evidence separation',async({page})=>{
 await page.goto('./#genes?gene=UNKNOWN_TEST');await expect(page.getByText(/No expression summary/)).toBeVisible()
 await page.goto('./#biomarkers');await expect(page.getByText(/2,211 matching/)).toBeVisible()
 await page.goto('./#networks');await page.getByLabel('Evidence layer').selectOption('predicted');await expect(page.getByText('Model hypotheses',{exact:true})).toBeVisible()
 await page.getByRole('button',{name:'List',exact:true}).click();await expect(page.getByText('Evidence ledger')).toBeVisible()
})
test('mobile navigation and known normal calls',async({page})=>{
 await page.setViewportSize({width:390,height:844});await page.goto('./');await page.getByRole('button',{name:'Toggle navigation'}).click()
 await page.getByRole('link',{name:'Model Performance'}).click();await page.getByRole('combobox',{name:'Examples',exact:true}).selectOption('Normal tissues')
 await expect(page.getByText(/Internal TCGA test/).first()).toBeVisible()
 expect(await page.evaluate(()=>document.documentElement.scrollWidth)).toBeLessThanOrEqual(391)
})
