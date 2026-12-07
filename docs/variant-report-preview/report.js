(function () {
  'use strict';

  function initialize() {
    var root = document.querySelector('.report');
    if (!root) return;

    var tabs = Array.prototype.slice.call(root.querySelectorAll('.tab[role="tab"]'));
    function activateTab(tab) {
      tabs.forEach(function (item) {
        var selected = item === tab;
        item.classList.toggle('active', selected);
        item.setAttribute('aria-selected', selected ? 'true' : 'false');
        item.tabIndex = selected ? 0 : -1;
        var panel = document.getElementById(item.getAttribute('aria-controls'));
        if (panel && root.contains(panel)) panel.hidden = !selected;
      });
    }

    tabs.forEach(function (tab, index) {
      tab.tabIndex = tab.getAttribute('aria-selected') === 'true' ? 0 : -1;
      tab.addEventListener('click', function () { activateTab(tab); });
      tab.addEventListener('keydown', function (event) {
        var nextIndex = null;
        if (event.key === 'ArrowRight') nextIndex = (index + 1) % tabs.length;
        if (event.key === 'ArrowLeft') nextIndex = (index + tabs.length - 1) % tabs.length;
        if (event.key === 'Home') nextIndex = 0;
        if (event.key === 'End') nextIndex = tabs.length - 1;
        if (nextIndex !== null) {
          event.preventDefault();
          tabs.forEach(function (item) { item.tabIndex = -1; });
          tabs[nextIndex].tabIndex = 0;
          tabs[nextIndex].focus();
        } else if (event.key === 'Enter' || event.key === ' ') {
          event.preventDefault();
          activateTab(tab);
        }
      });
    });

    root.querySelectorAll('.evidence-toggle').forEach(function (button) {
      button.addEventListener('click', function () {
        var evidence = document.getElementById(button.dataset.target);
        if (!evidence || !root.contains(evidence)) return;
        var expanded = button.getAttribute('aria-expanded') !== 'true';
        button.setAttribute('aria-expanded', expanded ? 'true' : 'false');
        var label = expanded ? 'Collapse' : 'Expand';
        if (button.firstChild && button.firstChild.nodeType === 3) button.firstChild.textContent = label;
        else button.insertBefore(document.createTextNode(label), button.firstChild);
        evidence.hidden = !expanded;
        var group = button.closest('.record-group');
        if (group) group.classList.toggle('is-expanded', expanded);
      });
    });

    var missingValues = ['', '.', '-', '--', '\u2014', 'na', 'n/a', 'null', 'none', 'nan'];
    function sortValue(cell, numeric) {
      var raw = cell ? (cell.hasAttribute('data-sort') ? cell.dataset.sort : cell.textContent) : '';
      raw = String(raw).trim();
      if (missingValues.indexOf(raw.toLowerCase()) !== -1) return null;
      if (numeric) {
        var number = Number(raw.replace(/%$/, '').trim());
        return Number.isFinite(number) ? number : null;
      }
      return raw;
    }

    root.querySelectorAll('.report-table').forEach(function (table) {
      var groups = Array.prototype.slice.call(table.querySelectorAll('tbody.record-group'));
      var searchInputs = Array.prototype.slice.call(root.querySelectorAll('.search')).filter(function (input) {
        return input.dataset.table === table.id;
      });
      var counters = Array.prototype.slice.call(root.querySelectorAll('.result-count')).filter(function (node) {
        return node.dataset.for === table.id;
      });
      var emptyStates = Array.prototype.slice.call(root.querySelectorAll('.empty-search')).filter(function (node) {
        return node.dataset.for === table.id;
      });
      var searchText = new Map();
      var originalOrder = new Map();
      groups.forEach(function (group, index) {
        searchText.set(group, group.textContent.toLowerCase());
        var original = Number(group.dataset.original);
        originalOrder.set(group, Number.isFinite(original) ? original : index);
      });

      function filterRows(query) {
        var needle = query.trim().toLowerCase();
        var shown = 0;
        groups.forEach(function (group) {
          var visible = !needle || searchText.get(group).indexOf(needle) !== -1;
          group.hidden = !visible;
          if (visible) shown += 1;
        });
        counters.forEach(function (counter) {
          var label = table.dataset.rowLabel || 'rows';
          counter.textContent = 'Showing ' + shown + ' of ' + groups.length + ' ' + label;
          counter.setAttribute('aria-live', 'polite');
          counter.setAttribute('aria-atomic', 'true');
        });
        emptyStates.forEach(function (node) { node.hidden = shown !== 0 || groups.length === 0; });
      }

      searchInputs.forEach(function (input) {
        input.addEventListener('input', function () { filterRows(input.value); });
        input.addEventListener('keydown', function (event) {
          if (event.key === 'Escape' && input.value) {
            input.value = '';
            filterRows('');
          }
        });
      });

      table.querySelectorAll('thead .sort-button').forEach(function (button) {
        button.addEventListener('click', function () {
          var header = button.closest('th');
          if (!header) return;
          var index = header.cellIndex;
          var ascending = header.getAttribute('aria-sort') !== 'ascending';
          var numeric = button.dataset.kind === 'number';
          var values = new Map();
          groups.forEach(function (group) {
            var row = group.querySelector('.summary-row');
            values.set(group, sortValue(row ? row.cells[index] : null, numeric));
          });
          groups.sort(function (a, b) {
            var av = values.get(a);
            var bv = values.get(b);
            if (av === null && bv !== null) return 1;
            if (bv === null && av !== null) return -1;
            var comparison = av === null ? 0 : (numeric ? av - bv : av.localeCompare(bv, undefined, { numeric: true, sensitivity: 'base' }));
            if (comparison === 0) return originalOrder.get(a) - originalOrder.get(b);
            return ascending ? comparison : -comparison;
          });
          table.querySelectorAll('thead th').forEach(function (item) {
            if (item.querySelector('.sort-button')) item.setAttribute('aria-sort', 'none');
          });
          header.setAttribute('aria-sort', ascending ? 'ascending' : 'descending');
          var fragment = document.createDocumentFragment();
          groups.forEach(function (group) { fragment.appendChild(group); });
          table.appendChild(fragment);
        });
      });
      filterRows(searchInputs.length ? searchInputs[0].value : '');
    });
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', initialize);
  else initialize();
})();
