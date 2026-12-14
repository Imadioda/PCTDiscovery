import {defineConfig} from '@playwright/test'
const existing=process.env.PCT_TEST_URL
export default defineConfig({testDir:'tests',testMatch:'*.spec.ts',workers:1,use:{baseURL:existing||'http://127.0.0.1:4173',launchOptions:{executablePath:process.env.PCT_CHROMIUM||undefined}},webServer:existing?undefined:{command:'npm run preview -- --host 127.0.0.1 --port 4173 --strictPort',url:'http://127.0.0.1:4173',reuseExistingServer:!process.env.CI}})
