export let lang: "ru" | "en" = "ru";
export const toggleLang = () => (lang = lang === "ru" ? "en" : "ru");
export const L = (ru: string, en: string) => (lang === "en" ? en : ru);
