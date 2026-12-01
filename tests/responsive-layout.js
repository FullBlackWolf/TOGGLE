// Run in a browser on any TOGGLE single-page article after styles load.
(() => {
  const root = document.documentElement;
  const main = document.querySelector('.layout--single #main');
  const article = main?.querySelector(':scope > .page');
  const content = article?.querySelector('.page__content');
  const errors = [];
  if (!article || !content) return { errors: ['Expected an article using the single layout.'] };

  const viewport = root.clientWidth;
  const width = Math.round(content.getBoundingClientRect().width);
  const hasToc = !!article.querySelector('.sidebar__right');
  if (root.scrollWidth > viewport + 1) errors.push('The document scrolls horizontally.');
  if (!hasToc && viewport >= 1000 && width < article.clientWidth * 0.94) {
    errors.push('A right-hand column consumes space on an article without a table of contents.');
  }
  if (viewport >= 1600 && main.clientWidth < Math.min(1520, viewport * 0.8)) {
    errors.push('The desktop layout is capped too narrowly.');
  }

  return { viewport, documentWidth: root.scrollWidth, mainWidth: main.clientWidth, articleWidth: article.clientWidth, contentWidth: width, hasToc, errors };
})()
