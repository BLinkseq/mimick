// @ts-check
import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import starlightUiTweaks from 'starlight-ui-tweaks'
import starlightScrollToTop from 'starlight-scroll-to-top'
import codeblocks from 'starlight-codeblocks';

export default defineConfig({
  site: 'https://blinkseq.github.io/mimick',
  base: '/mimick',
	integrations: [
    starlight({
      customCss: [
        './src/style/colors.css',
        './src/style/global.css',
        './src/style/tables.css',
        '@fontsource/opendyslexic/400.css',
        '@fontsource/opendyslexic/400-italic.css',
        '@fontsource/opendyslexic/700.css',
        '@fontsource/opendyslexic/700-italic.css',
      ],
      title: 'Mimick',
      logo: { src: '/src/assets/mimick_logo.png', replacesTitle: true },
      favicon: '/favicon.png',
      social: [{ icon: 'github', label: 'GitHub', href: 'https://github.com/BLinkseq/mimick' }],
      lastUpdated: true,
      pagination: false,
      editLink: {
        baseUrl: 'https://github.com/blinkseq/mimick/edit/main/docs/',
      },
      sidebar: [
        { slug: 'install' },
        { slug: 'usage' },
        { slug: 'data_formats' },
        { slug: 'algorithm' },
      ],
      components: {
       TwoColumnContent: "./src/components/RightTocToggle.astro",
      },
      head: [ // toggling accessbility fonts
        {
          tag: "script",
          content: `
        try {
            const font = localStorage.getItem("accessbility-site-font");
            if (["atkinson", "lexend", "opendyslexic"].includes(font)) {
                document.documentElement.dataset.siteFont = font;
            }
        } catch {}
      `
        },
        {
          tag: 'link',
          attrs: {
            rel: 'stylesheet',
            href: 'https://fonts.googleapis.com/css2?family=Atkinson+Hyperlegible+Next:ital,wght@0,200..800;1,200..800&family=Lexend:wght@100..900&display=swap',
          },
        },
      ],
      plugins: [
        codeblocks(),
        starlightUiTweaks({
          navbarLinks: [
            { label : 'Version: 4.0', href: "javascript:void(0);"},
            { label: "BLink-seq", href: "https://blinkseq.github.io"},
        ],
      }),
        starlightScrollToTop({
          showProgressRing: true,
          progressRingColor: '#b288f5',
          borderRadius: '50',
        }),
      ],
		}),
	],
});
