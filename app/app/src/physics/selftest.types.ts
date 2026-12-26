/** Shared shape of a self-test module (certificate runner). */
export interface SelfTest {
  name: string;
  run(): { name: string; ok: boolean; detail: string }[];
}
