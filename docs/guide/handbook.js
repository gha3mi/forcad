// Navigation and code stay usable without scripting.
const theme = document.querySelector('#doc-theme');
theme.value = document.documentElement.dataset.theme || 'system';
theme.addEventListener('change', () => {
    document.documentElement.dataset.theme = theme.value;
    try { localStorage.setItem('forcad-theme', theme.value); } catch {}
});
const searchInput = document.querySelector('.doc-search input');
document.addEventListener('keydown', event => {
    if (event.key === '/' && !event.altKey && !event.ctrlKey && !event.metaKey &&
        !event.target.matches('input, textarea, select, [contenteditable]') && searchInput) {
        event.preventDefault();
        searchInput.focus();
    }
});
const outline = document.querySelector('.outline');
const headings = document.querySelectorAll('.guide-article h2[id]');
if (outline && headings.length > 1) {
    outline.hidden = false;
    for (const heading of headings) {
        const link = document.createElement('a');
        link.href = '#' + heading.id;
        link.textContent = heading.textContent;
        outline.append(link);
    }
}
for (const pre of document.querySelectorAll('.guide-article pre')) {
    if (!navigator.clipboard) break;
    const button = document.createElement('button');
    button.className = 'copy-code';
    button.textContent = 'Copy';
    button.addEventListener('click', async () => {
        try {
            await navigator.clipboard.writeText(pre.textContent.trimEnd());
            button.textContent = 'Copied';
        } catch {
            const range = document.createRange();
            range.selectNodeContents(pre);
            window.getSelection().removeAllRanges();
            window.getSelection().addRange(range);
            button.textContent = 'Selected';
        }
        setTimeout(() => { button.textContent = 'Copy'; }, 1800);
    });
    pre.parentNode.insertBefore(button, pre);
}
