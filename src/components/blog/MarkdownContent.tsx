'use client'

import { useCallback, useEffect, useRef } from 'react'
import { useTheme } from 'next-themes'

const LIGHT_THEME_VARIABLES = {
  darkMode: false,
  background: '#f9fafb',
  fontFamily: 'Inter, system-ui, -apple-system, "Segoe UI", "PingFang SC", "Microsoft YaHei", sans-serif',
  fontSize: '14px',
  primaryColor: '#eff6ff',
  primaryTextColor: '#111827',
  primaryBorderColor: '#60a5fa',
  secondaryColor: '#f3f4f6',
  secondaryTextColor: '#1f2937',
  secondaryBorderColor: '#9ca3af',
  tertiaryColor: '#ffffff',
  tertiaryTextColor: '#1f2937',
  tertiaryBorderColor: '#cbd5e1',
  lineColor: '#475569',
  textColor: '#111827',
  mainBkg: '#eff6ff',
  nodeBorder: '#60a5fa',
  edgeLabelBackground: '#f9fafb',
  clusterBkg: '#f3f4f6',
  clusterBorder: '#cbd5e1',
  titleColor: '#111827',
  noteBkgColor: '#fef9c3',
  noteTextColor: '#1f2937',
  noteBorderColor: '#eab308',
  actorBkg: '#eff6ff',
  actorBorder: '#60a5fa',
  actorTextColor: '#111827',
  signalColor: '#475569',
  signalTextColor: '#111827',
  xyChart: {
    backgroundColor: '#f9fafb',
    titleColor: '#111827',
    dataLabelColor: '#111827',
    legendTextColor: '#374151',
    xAxisTitleColor: '#374151',
    xAxisLabelColor: '#374151',
    xAxisTickColor: '#6b7280',
    xAxisLineColor: '#6b7280',
    yAxisTitleColor: '#374151',
    yAxisLabelColor: '#374151',
    yAxisTickColor: '#6b7280',
    yAxisLineColor: '#6b7280',
    plotColorPalette: '#3b82f6,#10b981,#f59e0b,#ef4444,#8b5cf6,#06b6d4',
  },
}

const DARK_THEME_VARIABLES = {
  darkMode: true,
  background: '#1f2937',
  fontFamily: 'Inter, system-ui, -apple-system, "Segoe UI", "PingFang SC", "Microsoft YaHei", sans-serif',
  fontSize: '14px',
  primaryColor: '#1e3a5f',
  primaryTextColor: '#f3f4f6',
  primaryBorderColor: '#60a5fa',
  secondaryColor: '#374151',
  secondaryTextColor: '#f3f4f6',
  secondaryBorderColor: '#6b7280',
  tertiaryColor: '#111827',
  tertiaryTextColor: '#e5e7eb',
  tertiaryBorderColor: '#4b5563',
  lineColor: '#94a3b8',
  textColor: '#f3f4f6',
  mainBkg: '#1e3a5f',
  nodeBorder: '#60a5fa',
  edgeLabelBackground: '#1f2937',
  clusterBkg: '#111827',
  clusterBorder: '#4b5563',
  titleColor: '#f3f4f6',
  noteBkgColor: '#422006',
  noteTextColor: '#fef3c7',
  noteBorderColor: '#d97706',
  actorBkg: '#1e3a5f',
  actorBorder: '#60a5fa',
  actorTextColor: '#f3f4f6',
  signalColor: '#94a3b8',
  signalTextColor: '#f3f4f6',
  xyChart: {
    backgroundColor: '#1f2937',
    titleColor: '#f3f4f6',
    dataLabelColor: '#f3f4f6',
    legendTextColor: '#d1d5db',
    xAxisTitleColor: '#d1d5db',
    xAxisLabelColor: '#d1d5db',
    xAxisTickColor: '#9ca3af',
    xAxisLineColor: '#9ca3af',
    yAxisTitleColor: '#d1d5db',
    yAxisLabelColor: '#d1d5db',
    yAxisTickColor: '#9ca3af',
    yAxisLineColor: '#9ca3af',
    plotColorPalette: '#60a5fa,#34d399,#fbbf24,#f87171,#a78bfa,#22d3ee',
  },
}

function escapeHtml(s: string) {
  return s
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
}

/**
 * 在浏览器端渲染 Markdown 内容，并负责把 mermaid 占位元素渲染成 SVG。
 * 服务端只输出 <div class="mermaid">源码</div>，实际的图形渲染依赖浏览器，
 * 因此这里必须是客户端组件。
 *
 * mermaid 体积较大，这里用动态 import 按需加载：只有页面里确实存在
 * .mermaid 块时才拉取，普通文章不会白白加载这份 JS。
 */
export default function MarkdownContent({
  html,
  className = 'prose max-w-none',
}: {
  html: string
  className?: string
}) {
  const ref = useRef<HTMLDivElement>(null)
  const { resolvedTheme } = useTheme()
  // 渲染序号：每次渲染递增，异步完成时若发现已有更新的渲染，则丢弃本次结果。
  // 主题切换时（尤其首次挂载 resolvedTheme 为 undefined 后解析成真实主题）会
  // 并发触发多次 renderMermaid，不丢弃旧结果的话，慢的旧主题可能覆盖新主题。
  const renderSeqRef = useRef(0)
  // mermaid 需要唯一的 diagram id，重复 id 会抛错，用全局递增计数器保证唯一。
  const idCounterRef = useRef(0)

  const renderMermaid = useCallback(
    async (container: HTMLElement) => {
      const blocks = Array.from(container.querySelectorAll<HTMLElement>('.mermaid'))
      if (blocks.length === 0) return

      const mermaid = (await import('mermaid')).default
      const isDark = resolvedTheme === 'dark'
      mermaid.initialize({
        startOnLoad: false,
        securityLevel: 'strict',
        theme: 'base',
        themeVariables: isDark ? DARK_THEME_VARIABLES : LIGHT_THEME_VARIABLES,
      })

      const seq = ++renderSeqRef.current
      for (const el of blocks) {
        // 源码优先从 data-mermaid-src 读取（首次渲染后 textContent 已被 SVG 覆盖）
        const source = el.getAttribute('data-mermaid-src') ?? (el.textContent ?? '').trim()
        if (!source) continue

        const id = `mermaid-${idCounterRef.current++}`
        try {
          const { svg } = await mermaid.render(id, source)
          if (seq !== renderSeqRef.current) return // 已有更新的渲染，丢弃过期结果
          el.innerHTML = svg
        } catch (err) {
          console.error('Mermaid 渲染失败:', err)
          if (seq === renderSeqRef.current) {
            el.innerHTML = `<pre style="color:#dc2626;white-space:pre-wrap;overflow:auto;">${escapeHtml(source)}</pre>`
          }
        }
      }
    },
    [resolvedTheme],
  )

  // 只在主题确定后渲染；主题或 html 变化时重渲染（从 data 属性重新取源码）。
  useEffect(() => {
    if (!resolvedTheme) return
    const container = ref.current
    if (!container) return
    renderMermaid(container)
  }, [resolvedTheme, html, renderMermaid])

  return <div ref={ref} className={className} dangerouslySetInnerHTML={{ __html: html }} />
}