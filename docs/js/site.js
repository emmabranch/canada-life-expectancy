// site.js: helpers shared by the pages of "Where the years went".
// Import in an {ojs} cell:  import {shortName, lowerName, e0Published, colours} from "./js/site.js"

// Published life expectancy at birth, StatCan table 13-10-0837-01
export const e0Published = {
  "2019": {"Both sexes": 82.22, "Males": 80.10, "Females": 84.32},
  "2021": {"Both sexes": 81.50, "Males": 79.11, "Females": 83.91},
  "2024": {"Both sexes": 82.16, "Males": 80.03, "Females": 84.29}
};

// Shorter cause labels for charts
export const shortName = {
  "Influenza, pneumonia, and other acute lower respiratory infections": "Influenza and pneumonia",
  "Chronic lower respiratory diseases": "Chronic lung diseases",
  "Cerebrovascular diseases": "Stroke",
  "Dementia and Alzheimer's disease": "Dementia and Alzheimer's"
};
export const nameOf = c => shortName[c] ?? c;

// First letter lower-cased for use mid-sentence (keeps COVID-19, COPD, Alzheimer's)
export const lowerName = c => { const n = nameOf(c); return n.startsWith("COVID") ? n : n[0].toLowerCase() + n.slice(1); };

// Project colours (brand kit: canada-life-expectancy)
export const colours = {red: "#E0002B", pink: "#FFB8DA", light: "#FFD6E8", darkRed: "#8C001B"};

// Signed number with a true minus sign
export const signed = (v, d = 2) => (v >= 0 ? "+" : "−") + Math.abs(v).toFixed(d);

// Short age labels for axes: "under 1 year" -> "<1", "5 to 9 years" -> "5–9", "90 years and over" -> "90+"
export const ageShort = a => a === "under 1 year" ? "<1" : a === "90 years and over" ? "90+" : a.replace(" years", "").replace(" to ", "–");
