import {test,expect} from '@playwright/test'
import {mkdirSync} from 'node:fs'
test('visual QA and reproducible research screenshots',async({page})=>{
 const errors:string[]=[];page.on('pageerror',e=>errors.push(e.message))
 await page.setViewportSize({width:1440,height:1000});await page.goto('./')
 await expect(page.locator('.hero-scene svg circle')).toHaveCount(2401)
 mkdirSync('docs/images',{recursive:true})
 await page.screenshot({path:'docs/images/overview.png'})
 await page.goto('./#atlas');await expect(page.getByText('10,438 visible samples')).toBeVisible()
 await expect(page.locator('.plotwrap canvas:visible').first()).toBeVisible()
 await page.screenshot({path:'docs/images/atlas.png'})
 await page.goto('./#networks');await expect(page.locator('.plotwrap canvas:visible').first()).toBeVisible()
 await page.screenshot({path:'docs/images/networks.png'})
 await page.goto('./#genes?gene=HGNC%3A11998');await expect(page.getByRole('heading',{name:'TP53',exact:true})).toBeVisible()
 await page.getByText('Explore heatmap',{exact:true}).click();await expect(page.getByText('Primary tumors only',{exact:false})).toBeVisible()
 expect(errors).toEqual([])
})
